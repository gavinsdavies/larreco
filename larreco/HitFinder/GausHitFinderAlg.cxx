////////////////////////////////////////////////////////////////////////
//
// GausHitFinderAlg: see the header. The code comes from GausHitFinder_module.cc.
//
////////////////////////////////////////////////////////////////////////

#include "larreco/HitFinder/GausHitFinderAlg.h"

// C/C++ standard library
#include <algorithm> // std::sort(), std::find_if(), std::min()
#include <cmath>     // std::sqrt(), std::isnan()
#include <functional>
#include <iostream>
#include <iterator> // std::distance()
#include <limits>
#include <numeric> // std::accumulate()

// LArSoft Includes
#include "larcorealg/Geometry/WireReadoutGeom.h"
#include "larcoreobj/SimpleTypesAndConstants/RawTypes.h" // raw::ChannelID_t
// PHLEX-TRANSITIONAL: configured from a fhicl::ParameterSet, logs with MessageLogger
#include "larreco/HitFinder/HitFilterAlg.h"

// ROOT Includes
#include "TMath.h"

#include "tbb/parallel_for.h"

namespace hit {

  //  This algorithm uses the fact that deconvolved signals are very smooth
  //  and looks for hits as areas between local minima that have signal above
  //  threshold.
  //-------------------------------------------------
  GausHitROIResult findHitsInROI(
    GausHitFinderConfig const& cfg,
    recob::Wire const& wire,
    geo::WireID const& wid,
    recob::Wire::RegionsOfInterest_t::datarange_t const& range,
    geo::WireReadoutGeom const& wireReadoutGeom,
    unsigned int const eventCount,
    HitFilterAlg const* hitFilterAlg,
    std::vector<std::unique_ptr<reco_tool::ICandidateHitFinder>> const& hitFinderToolVec,
    reco_tool::IPeakFitter const& peakFitterTool)
  {
    GausHitROIResult result;

    //#################################################
    //###    Set the charge determination method    ###
    //### Default is to compute the normalized area ###
    //#################################################
    std::function<double(double, double, double, double, int, int)> chargeFunc =
      [](double /* peakMean */,
         double peakAmp,
         double peakWidth,
         double areaNorm,
         int /* low */,
         int /* hi */) { return std::sqrt(2 * TMath::Pi()) * peakAmp * peakWidth / areaNorm; };

    //##############################################
    //### Alternative is to integrate over pulse ###
    //##############################################
    if (cfg.areaMethod == 0)
      chargeFunc = [](double peakMean,
                      double peakAmp,
                      double peakWidth,
                      double /* areaNorm */,
                      int low,
                      int hi) {
        double charge(0);
        for (int sigPos = low; sigPos < hi; sigPos++)
          charge += peakAmp * TMath::Gaus(sigPos, peakMean, peakWidth);
        return charge;
      };

    raw::ChannelID_t channel = wire.Channel();

    // We need to know the plane to look up parameters
    geo::PlaneID::PlaneID_t plane = wid.Plane;

    // ROI start time
    raw::TDCtick_t roiFirstBinTick = range.begin_index();

    // ###########################################################
    // ### Scan the waveform and find candidate peaks + merge  ###
    // ###########################################################

    reco_tool::ICandidateHitFinder::HitCandidateVec hitCandidateVec;
    reco_tool::ICandidateHitFinder::MergeHitCandidateVec mergedCandidateHitVec;

    hitFinderToolVec.at(plane)->findHitCandidates(range, 0, channel, eventCount, hitCandidateVec);
    hitFinderToolVec.at(plane)->MergeHitCandidates(range, hitCandidateVec, mergedCandidateHitVec);

    // #######################################################
    // ### Lets loop over the pulses we found on this wire ###
    // #######################################################

    for (auto& mergedCands : mergedCandidateHitVec) {
      int startT = mergedCands.front().startTick;
      int endT = mergedCands.back().stopTick;

      // ### Putting in a protection in case things went wrong ###
      // ### In the end, this primarily catches the case where ###
      // ### a fake pulse is at the start of the ROI           ###
      if (endT - startT < 5) continue;

      // #######################################################
      // ### Clearing the parameter vector for the new Pulse ###
      // #######################################################

      // === Setting The Number Of Gaussians to try ===
      int nGausForFit = mergedCands.size();

      // ##################################################
      // ### Calling the function for fitting Gaussians ###
      // ##################################################
      double chi2PerNDF(0.);
      int NDF(1);
      /*stand alone
        reco_tool::IPeakFitter::PeakParamsVec peakParamsVec(nGausForFit);
        */
      reco_tool::IPeakFitter::PeakParamsVec peakParamsVec;

      // #######################################################
      // ### If # requested Gaussians is too large then punt ###
      // #######################################################
      if (mergedCands.size() <= cfg.maxMultiHit) {
        peakFitterTool.findPeakParameters(
          range.data(), mergedCands, peakParamsVec, chi2PerNDF, NDF);

        // If the chi2 is infinite then there is a real problem so we bail
        if (!(chi2PerNDF < std::numeric_limits<double>::infinity())) {
          chi2PerNDF = 2. * cfg.chi2NDF;
          NDF = 2;
        }

        result.firstChi2.push_back(chi2PerNDF);
      }

      // #######################################################
      // ### If too large then force alternate solution      ###
      // ### - Make n hits from pulse train where n will     ###
      // ###   depend on the fhicl parameter fLongPulseWidth ###
      // ### Also do this if chi^2 is too large              ###
      // #######################################################
      if (mergedCands.size() > cfg.maxMultiHit || nGausForFit * chi2PerNDF > cfg.chi2NDF) {
        int longPulseWidth = cfg.longPulseWidthVec.at(plane);
        int nHitsThisPulse = (endT - startT) / longPulseWidth;

        if (nHitsThisPulse > cfg.longMaxHitsVec.at(plane)) {
          nHitsThisPulse = cfg.longMaxHitsVec.at(plane);
          longPulseWidth = (endT - startT) / nHitsThisPulse;
        }

        if (nHitsThisPulse * longPulseWidth < endT - startT) nHitsThisPulse++;

        int firstTick = startT;
        int lastTick = std::min(firstTick + longPulseWidth, endT);

        peakParamsVec.clear();
        nGausForFit = nHitsThisPulse;
        NDF = 1.;
        chi2PerNDF = chi2PerNDF > cfg.chi2NDF ? chi2PerNDF : -1.;

        for (int hitIdx = 0; hitIdx < nHitsThisPulse; hitIdx++) {
          // This hit parameters
          double ROIsumADC =
            std::accumulate(range.begin() + firstTick, range.begin() + lastTick, 0.);
          double peakSigma = (lastTick - firstTick) / 3.;  // Set the width...
          double peakAmp = 0.3989 * ROIsumADC / peakSigma; // Use gaussian formulation
          double peakMean = (firstTick + lastTick) / 2.;

          // Store hit params
          reco_tool::IPeakFitter::PeakFitParams_t peakParams;

          peakParams.peakCenter = peakMean;
          peakParams.peakCenterError = 0.1 * peakMean;
          peakParams.peakSigma = peakSigma;
          peakParams.peakSigmaError = 0.1 * peakSigma;
          peakParams.peakAmplitude = peakAmp;
          peakParams.peakAmplitudeError = 0.1 * peakAmp;

          peakParamsVec.push_back(peakParams);

          // set for next loop
          firstTick = lastTick;
          lastTick = std::min(lastTick + longPulseWidth, endT);
        }
      }

      // #######################################################
      // ### Loop through returned peaks and make recob hits ###
      // #######################################################

      int numHits(0);

      // Make a container for what will be the filtered collection
      std::vector<recob::Hit> filteredHitVec;

      float nextpeak(0);
      float prevpeak(0);
      float nextpeakSig(0);
      float prevpeakSig(0);
      float nsigmaADC(2.0);
      float newright(0);
      float newleft(0);
      for (const auto& peakParams : peakParamsVec) {
        // Extract values for this hit
        float peakAmp = peakParams.peakAmplitude;
        float peakMean = peakParams.peakCenter;
        float peakWidth = peakParams.peakSigma;

        //std::cout<<" ans hits "<<numHits<<" gaus "<<nGausForFit<<std::endl;

        //ANS get prev and next
        if (numHits == 0) {
          newleft = -9999;
          newright = 9999;
          nextpeak = 0;
          prevpeak = 0;
          nextpeakSig = 0;
          prevpeakSig = 0;
        }
        if (numHits < nGausForFit - 1) {
          nextpeak = (peakParamsVec.at(numHits + 1)).peakCenter;
          nextpeakSig = (peakParamsVec.at(numHits + 1)).peakSigma;
          //std::cout<<" ans size "<<peakParamsVec.size()<<" hit "<<numHits<<" next peak "<<nextpeak<<" sig "<<nextpeakSig<<std::endl;
        }
        if (numHits > 0) {
          prevpeak = (peakParamsVec.at(numHits - 1)).peakCenter;
          prevpeakSig = (peakParamsVec.at(numHits - 1)).peakSigma;
          //std::cout<<" ans size "<<peakParamsVec.size()<<"hit "<<numHits<<" prev peak "<<prevpeak<<" sig "<<prevpeakSig<<std::endl;
        }

        // Place one bit of protection here
        if (std::isnan(peakAmp)) {
          // PHLEX-TRANSITIONAL: logging, straight to std::cout
          std::cout << "**** hit peak amplitude is a nan! Channel: " << channel
                    << ", start tick: " << startT << std::endl;
          continue;
        }

        // Extract errors
        float peakAmpErr = peakParams.peakAmplitudeError;
        float peakMeanErr = peakParams.peakCenterError;
        float peakWidthErr = peakParams.peakSigmaError;

        // ### Charge ###
        float charge =
          chargeFunc(peakMean, peakAmp, peakWidth, cfg.areaNormsVec[plane], startT, endT);
        ;
        float chargeErr =
          std::sqrt(TMath::Pi()) * (peakAmpErr * peakWidthErr + peakWidthErr * peakAmpErr);

        // ### limits for getting sums
        std::vector<float>::const_iterator sumStartItr = range.begin() + startT;
        std::vector<float>::const_iterator sumEndItr = range.begin() + endT;

        //### limits for the sum of the Hit based on the gaussian peak and sigma
        std::vector<float>::const_iterator HitsumStartItr =
          range.begin() + peakMean - nsigmaADC * peakWidth;
        std::vector<float>::const_iterator HitsumEndItr =
          range.begin() + peakMean + nsigmaADC * peakWidth;

        if (nGausForFit > 1) {
          if (numHits > 0) {
            if ((peakMean - nsigmaADC * peakWidth) < (prevpeak + nsigmaADC * prevpeakSig)) {
              float difPeak = peakMean - prevpeak;
              float weightpeak = prevpeakSig / (prevpeakSig + peakWidth);
              HitsumStartItr = range.begin() + prevpeak + difPeak * weightpeak;
              newleft = prevpeak + difPeak * weightpeak;
            }
          }

          if (numHits < nGausForFit - 1) {
            if ((peakMean + nsigmaADC * peakWidth) > (nextpeak - nsigmaADC * nextpeakSig)) {
              float difPeak = nextpeak - peakMean;
              float weightpeak = peakWidth / (nextpeakSig + peakWidth);
              HitsumEndItr = range.begin() + peakMean + difPeak * weightpeak;
              newright = peakMean + difPeak * weightpeak;
            }
          }
        }

        //protection to avoid negative ranges
        if (newright - newleft < 0) continue;

        //avoid ranges out of ROI if it happens
        if (HitsumStartItr < sumStartItr) HitsumStartItr = sumStartItr;

        if (HitsumEndItr > sumEndItr) HitsumEndItr = sumEndItr;

        if (HitsumStartItr > HitsumEndItr) continue;

        // ### Sum of ADC counts
        double ROIsumADC = std::accumulate(sumStartItr, sumEndItr, 0.);
        double HitsumADC = std::accumulate(HitsumStartItr, HitsumEndItr, 0.);

        // ok, now create the hit
        // (the same content as from recob::HitCreator, which needs art services)
        const recob::Hit hit(wire.Channel(),             // channel
                             startT + roiFirstBinTick,   // start_tick TODO check
                             endT + roiFirstBinTick,     // end_tick TODO check
                             peakMean + roiFirstBinTick, // peak_time
                             peakMeanErr,                // sigma_peak_time
                             peakWidth,                  // rms
                             peakAmp,                    // peak_amplitude
                             peakAmpErr,                 // sigma_peak_amplitude
                             ROIsumADC,                  // summedADC of the ROI
                             HitsumADC,                  // summedADC of the Hit
                             charge,                     // hit_integral
                             chargeErr,                  // hit_sigma_integral
                             nGausForFit,                // multiplicity
                             numHits,    // local_index TODO check that the order is correct
                             chi2PerNDF, // goodness_of_fit
                             NDF,        // dof
                             wire.View(),                                // view
                             wireReadoutGeom.SignalType(wire.Channel()), // signal type
                             wid                                         // wire ID
        );

        if (cfg.filterHits) filteredHitVec.push_back(hit);

        // This loop will store ALL hits
        result.allHits.push_back(hit);

        numHits++;
      } // <---End loop over gaussians

      // Should we filter hits?
      if (cfg.filterHits && !filteredHitVec.empty()) {
        // #######################################################################
        // Is all this sorting really necessary?  Would it be faster to just loop
        // through the hits and perform simple cuts on amplitude and width on a
        // hit-by-hit basis, either here in the module (using fPulseHeightCuts and
        // fPulseWidthCuts) or in HitFilterAlg?
        // #######################################################################

        // Sort in ascending peak height
        std::sort(filteredHitVec.begin(),
                  filteredHitVec.end(),
                  [](const auto& left, const auto& right) {
                    return left.PeakAmplitude() > right.PeakAmplitude();
                  });

        // Reject if the first hit fails the PH/wid cuts
        if (filteredHitVec.front().PeakAmplitude() < cfg.pulseHeightCuts.at(plane) ||
            filteredHitVec.front().RMS() < cfg.pulseWidthCuts.at(plane))
          filteredHitVec.clear();

        // Now check other hits in the snippet
        if (filteredHitVec.size() > 1) {
          // The largest pulse height will now be at the front...
          float largestPH = filteredHitVec.front().PeakAmplitude();

          // Find where the pulse heights drop below threshold
          float threshold(cfg.pulseRatioCuts.at(plane));

          std::vector<recob::Hit>::iterator smallHitItr = std::find_if(
            filteredHitVec.begin(), filteredHitVec.end(), [largestPH, threshold](const auto& hit) {
              return hit.PeakAmplitude() < 8. && hit.PeakAmplitude() / largestPH < threshold;
            });

          // Shrink to fit
          if (smallHitItr != filteredHitVec.end())
            filteredHitVec.resize(std::distance(filteredHitVec.begin(), smallHitItr));

          // Resort in time order
          std::sort(filteredHitVec.begin(),
                    filteredHitVec.end(),
                    [](const auto& left, const auto& right) {
                      return left.PeakTime() < right.PeakTime();
                    });
        }

        // Copy the hits we want to keep to the filtered hit collection
        for (const auto& filteredHit : filteredHitVec)
          if (!hitFilterAlg || hitFilterAlg->IsGoodHit(filteredHit)) {
            result.filteredHits.push_back(filteredHit);
          }

        result.chi2.push_back(chi2PerNDF);
      }
    } //<---End loop over merged candidate hits

    return result;
  } // End of findHitsInROI()

  //-------------------------------------------------
  //-------------------------------------------------
  GausHitFinderResult findHitsWithGaussians(
    GausHitFinderConfig const& cfg,
    std::vector<recob::Wire const*> const& wires,
    geo::WireReadoutGeom const& wireReadoutGeom,
    unsigned int const eventCount,
    HitFilterAlg const* hitFilterAlg,
    std::vector<std::unique_ptr<reco_tool::ICandidateHitFinder>> const& hitFinderToolVec,
    reco_tool::IPeakFitter const& peakFitterTool)
  {
    // One slot for each ROI of each wire: every task writes only its own slot
    std::vector<std::vector<GausHitROIResult>> roiResults(wires.size());

    //##############################
    //### Looping over the wires ###
    //##############################
    tbb::parallel_for(
      static_cast<std::size_t>(0),
      wires.size(),
      [&](std::size_t wireIter) {
        // ####################################
        // ### Getting this particular wire ###
        // ####################################
        recob::Wire const& wire = *wires[wireIter];

        // --- Setting Channel Number and Signal type ---

        raw::ChannelID_t channel = wire.Channel();

        // get the WireID for this hit
        std::vector<geo::WireID> wids = wireReadoutGeom.ChannelToWire(channel);
        // for now, just take the first option returned from ChannelToWire
        geo::WireID wid = wids[0];

        // #################################################
        // ### Set up to loop over ROI's for this wire   ###
        // #################################################
        const recob::Wire::RegionsOfInterest_t& signalROI = wire.SignalROI();

        roiResults[wireIter].resize(signalROI.n_ranges());

        tbb::parallel_for(
          static_cast<std::size_t>(0),
          signalROI.n_ranges(),
          [&](std::size_t rangeIter) {
            roiResults[wireIter][rangeIter] = findHitsInROI(cfg,
                                                            wire,
                                                            wid,
                                                            signalROI.range(rangeIter),
                                                            wireReadoutGeom,
                                                            eventCount,
                                                            hitFilterAlg,
                                                            hitFinderToolVec,
                                                            peakFitterTool);
          } //<---End looping over ROI's
        );  //end tbb parallel for
      }     //<---End looping over all the wires
    );      //end tbb parallel for

    // Put the results together in the order of the wires and of their ROI's. This is the order
    // the loops above run in when there is a single thread.
    GausHitFinderResult result;
    for (std::size_t wireIter = 0; wireIter < roiResults.size(); ++wireIter) {
      for (GausHitROIResult const& roi : roiResults[wireIter]) {
        result.allHits.insert(result.allHits.end(), roi.allHits.begin(), roi.allHits.end());
        result.allHitWires.insert(result.allHitWires.end(), roi.allHits.size(), wireIter);

        result.filteredHits.insert(
          result.filteredHits.end(), roi.filteredHits.begin(), roi.filteredHits.end());
        result.filteredHitWires.insert(
          result.filteredHitWires.end(), roi.filteredHits.size(), wireIter);

        result.firstChi2.insert(
          result.firstChi2.end(), roi.firstChi2.begin(), roi.firstChi2.end());
        result.chi2.insert(result.chi2.end(), roi.chi2.begin(), roi.chi2.end());
      }
    }

    return result;
  } // End of findHitsWithGaussians()

} // end of hit namespace
