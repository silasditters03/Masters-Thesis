// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file taskD0Dstar.cxx
/// \brief D0 analysis task
///
/// \author Gian Michele Innocenti <gian.michele.innocenti@cern.ch>, CERN
/// \author Vít Kučera <vit.kucera@cern.ch>, CERN
/// \author Minjung Kim <minjung.kim@cern.ch>, CERN
/// \author Silas Ditters

#include "PWGHF/Core/CentralityEstimation.h"
#include "PWGHF/Core/DecayChannels.h"
#include "PWGHF/Core/HfHelper.h"
#include "PWGHF/Core/SelectorCuts.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGHF/DataModel/TrackIndexSkimmingTables.h"
#include "PWGHF/Utils/utilsEvSelHf.h"
#include "PWGHF/Utils/utilsUpcHf.h"
#include "PWGLF/DataModel/mcCentrality.h"
#include "PWGUD/Core/UPCHelpers.h"

#include "Common/CCDB/ctpRateFetcher.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <THnSparse.h>

#include <Rtypes.h>

#include <algorithm> // std::min
#include <array>
#include <cstdint>
#include <numeric>
#include <cmath>
#include <string>
#include <unordered_map>
#include <vector>
#include <Math/Vector4D.h>
#include <map>
#include <unordered_set>
#include <utility>
#include <type_traits>

using namespace o2;
using namespace o2::analysis;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::hf_centrality;
using namespace o2::hf_occupancy;
using namespace o2::hf_evsel;
using namespace o2::analysis::hf_upc;

/// D0-D* analysis task
namespace
{
enum CandTypeSel {
  SigD0 = 0,      // Signal D0
  SigD0bar,       // Signal D0bar
  ReflectedD0,    // Reflected D0
  ReflectedD0bar, // Reflected D0bar
  PureSigD0,      // Signal D0 exclude Reflected D0bar
  PureSigD0bar    // Signal D0bar exclude Reflected D0
};
} // namespace
struct HfTaskD0Dstar {
  enum RecoEventStatus {
    NoRecoCollision = 0,
    NoSelectedRecoCollision,
    SelectedRecoCollision
  };

  Configurable<int> selectionFlagD0{"selectionFlagD0", 1, "Selection Flag for D0"};
  Configurable<int> selectionFlagD0bar{"selectionFlagD0bar", 1, "Selection Flag for D0bar"};
  Configurable<bool> selectionFlagDstarToD0Pi{"selectionFlagDstarToD0Pi", true, "Final selection flag for D* candidates"};
  Configurable<bool> selectionFlagHfD0ToPiK{"selectionFlagHfD0ToPiK", true, "D0 decay-type flag for D* candidates"};
  Configurable<double> yCandGenMax{"yCandGenMax", 0.5, "max. gen particle rapidity"};
  Configurable<double> yCandRecoMax{"yCandRecoMax", 0.8, "max. cand. rapidity"};
  Configurable<double> yTccRecoMax{"yTccRecoMax", 0.8, "Maximum absolute reconstructed D0-D* pair rapidity; negative disables cut"};
  Configurable<double> yTccGenMax{"yTccGenMax", 0.8, "Maximum absolute generated D0-Dstar pair rapidity; negative disables cut"};
  Configurable<double> etaGenMesonMax{"etaGenMesonMax", 0.9, "Maximum absolute eta of each generated D0 and Dstar; negative disables cut"};
  Configurable<int> selectionFlagHf{"selectionFlagHf", 1, "Selection Flag for HF flagged candidates"};
  Configurable<int> selectionTopol{"selectionTopol", 1, "Selection Flag for topologically selected candidates"};
  Configurable<int> selectionCand{"selectionCand", 1, "Selection Flag for conj. topol. selected candidates"};
  Configurable<int> selectionPid{"selectionPid", 1, "Selection Flag for reco PID candidates"};
  Configurable<std::vector<double>> binsPt{"binsPt", std::vector<double>{hf_cuts_d0_to_pi_k::vecBinsPt}, "pT bin limits"};
  Configurable<int> centEstimator{"centEstimator", 0, "Centrality estimation (None: 0, FT0C: 2, FT0M: 3)"};
  Configurable<bool> fillEventStatus{"fillEventStatus", false, "Use generated centrality in hSparseAcc and append reco-event status (requires storeCentrality)"};
  Configurable<int> occEstimator{"occEstimator", 0, "Occupancy estimation (None: 0, ITS: 1, FT0C: 2)"};
  Configurable<bool> storeCentrality{"storeCentrality", false, "Flag to store centrality information"};
  Configurable<bool> storeOccupancyAndIR{"storeOccupancyAndIR", false, "Flag to store occupancy information and interaction rate"};
  Configurable<bool> storeTrackQuality{"storeTrackQuality", false, "Flag to store track quality information"};
  Configurable<bool> storeZdcEnergy{"storeZdcEnergy", false, "Flag to store ZDC energy info"};
  Configurable<bool> storeZdcTime{"storeZdcTime", false, "Flag to store ZDC time info"};
  Configurable<bool> storeEtaProngs{"storeEtaProngs", false, "Flag to store eta of the prongs"};
  // ML inference
  Configurable<bool> applyMl{"applyMl", false, "Flag to apply ML selections"};
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::string> irSource{"irSource", "ZNC hadronic", "Estimator of the interaction rate (Recommended: pp --> T0VTX, Pb-Pb --> ZNC hadronic)"};

  HfEventSelection hfEvSel;         // event selection and monitoring
  HfUpcGapThresholds upcThresholds; // UPC gap determination thresholds
  ctpRateFetcher mRateFetcher;

  SliceCache cache;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};

  using D0Candidates = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0>>;
  using D0CandidatesMc = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0, aod::HfCand2ProngMcRec>>;
  using D0CandidatesKF = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0, aod::HfCand2ProngKF>>;
  using D0CandidatesMcKF = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0, aod::HfCand2ProngKF, aod::HfCand2ProngMcRec>>;

  using D0CandidatesMl = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0, aod::HfMlD0>>;
  using D0CandidatesMlMc = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0, aod::HfMlD0, aod::HfCand2ProngMcRec>>;
  using D0CandidatesMlKF = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0, aod::HfMlD0, aod::HfCand2ProngKF>>;
  using D0CandidatesMlMcKF = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0, aod::HfMlD0, aod::HfCand2ProngKF, aod::HfCand2ProngMcRec>>;

  // Reconstructed D* candidates with their D0 daughters and selection flags.
  using DstarCandidates = soa::Join<aod::HfD0FromDstar, aod::HfCandDstars, aod::HfSelDstarToD0Pi>;
  // Reconstructed candidates with MC matching information.
  using DstarCandidatesMc = soa::Join<aod::HfD0FromDstar, aod::HfCandDstars, aod::HfSelDstarToD0Pi, aod::HfCandDstarMcRec>;
  // Reconstructed candidates with ML scores.
  using DstarCandidatesMl = soa::Join<aod::HfD0FromDstar, aod::HfCandDstars, aod::HfSelDstarToD0Pi, aod::HfMlDstarToD0Pi>;
  // Reconstructed candidates with ML scores and MC matching information.
  using DstarCandidatesMlMc = soa::Join<aod::HfD0FromDstar, aod::HfCandDstars, aod::HfSelDstarToD0Pi, aod::HfMlDstarToD0Pi, aod::HfCandDstarMcRec>;
  
  using Collisions = soa::Join<aod::Collisions, aod::EvSels, aod::PVMults>;
  using CollisionsCent = soa::Join<aod::Collisions, aod::EvSels, aod::PVMults, aod::CentFT0Ms, aod::CentFT0Cs>;
  using CollisionsWithMcLabels = soa::Join<aod::Collisions, aod::McCollisionLabels, aod::EvSels, aod::PVMults>;
  using CollisionsWithMcLabelsCent = soa::Join<aod::Collisions, aod::McCollisionLabels, aod::EvSels, aod::PVMults, aod::CentFT0Ms, aod::CentFT0Cs>;
  using McCollisionsWithCentrality = soa::Join<aod::McCollisions, aod::McCentFT0Cs, aod::McCentFT0Ms>;
  using TracksSelQuality = soa::Join<aod::TracksExtra, aod::TracksWMc, aod::TracksDCA>;
  using TracksWPid = soa::Join<o2::aod::FullTracks, aod::TracksDCA, o2::aod::TrackSelection, aod::TracksPidPi, aod::PidTpcTofFullPi, aod::TracksPidKa, aod::PidTpcTofFullKa, aod::TracksPidPr, aod::PidTpcTofFullPr>;
  // using TracksWithExtra = o2::soa::Join<o2::aod::FullTracks, o2::aod::TrackSelection>;
  Filter filterD0Flag = (o2::aod::hf_track_index::hfflag & static_cast<uint8_t>(BIT(aod::hf_cand_2prong::DecayType::D0ToPiK))) != static_cast<uint8_t>(0);
  Preslice<TracksWPid> perCol = aod::track::collisionId;
  Preslice<aod::HfCand2Prong> candD0PerCollision = aod::hf_cand::collisionId; //D0 candidate per collision

  PresliceUnsorted<CollisionsWithMcLabels> colPerMcCollision = aod::mccollisionlabel::mcCollisionId;
  PresliceUnsorted<CollisionsWithMcLabelsCent> colPerMcCollisionCent = aod::mccollisionlabel::mcCollisionId;

  Partition<D0Candidates> selectedD0Candidates = aod::hf_sel_candidate_d0::isSelD0 >= selectionFlagD0 || aod::hf_sel_candidate_d0::isSelD0bar >= selectionFlagD0bar;
  Partition<D0CandidatesKF> selectedD0CandidatesKF = aod::hf_sel_candidate_d0::isSelD0 >= selectionFlagD0 || aod::hf_sel_candidate_d0::isSelD0bar >= selectionFlagD0bar;
  Partition<D0CandidatesMc> selectedD0CandidatesMc = aod::hf_sel_candidate_d0::isRecoHfFlag >= selectionFlagHf;
  Partition<D0CandidatesMcKF> selectedD0CandidatesMcKF = aod::hf_sel_candidate_d0::isRecoHfFlag >= selectionFlagHf;

  Partition<D0CandidatesMl> selectedD0CandidatesMl = aod::hf_sel_candidate_d0::isSelD0 >= selectionFlagD0 || aod::hf_sel_candidate_d0::isSelD0bar >= selectionFlagD0bar;
  Partition<D0CandidatesMlKF> selectedD0CandidatesMlKF = aod::hf_sel_candidate_d0::isSelD0 >= selectionFlagD0 || aod::hf_sel_candidate_d0::isSelD0bar >= selectionFlagD0bar;
  Partition<D0CandidatesMlMc> selectedD0CandidatesMlMc = aod::hf_sel_candidate_d0::isRecoHfFlag >= selectionFlagHf;
  Partition<D0CandidatesMlMcKF> selectedD0CandidatesMlMcKF = aod::hf_sel_candidate_d0::isRecoHfFlag >= selectionFlagHf;

  // Reconstructed data: candidates passing the final D* selection.
  Partition<DstarCandidates> selectedDstarCandidates = aod::hf_sel_candidate_dstar::isSelDstarToD0Pi == selectionFlagDstarToD0Pi;
  Partition<DstarCandidatesMl> selectedDstarCandidatesMl = aod::hf_sel_candidate_dstar::isSelDstarToD0Pi == selectionFlagDstarToD0Pi;
  // Reconstructed MC: retain candidates passing the D0 decay-type flag,
  // allowing the later analysis to study each selection stage.
  Partition<DstarCandidatesMc> selectedDstarCandidatesMc = aod::hf_sel_candidate_dstar::isRecoD0Flag == selectionFlagHfD0ToPiK;
  Partition<DstarCandidatesMlMc> selectedDstarCandidatesMlMc = aod::hf_sel_candidate_dstar::isRecoD0Flag == selectionFlagHfD0ToPiK;

  // ThnSparse for ML outputScores and Vars
  ConfigurableAxis thnConfigAxisBkgScore{"thnConfigAxisBkgScore", {50, 0, 1}, "Bkg score bins"};
  ConfigurableAxis thnConfigAxisNonPromptScore{"thnConfigAxisNonPromptScore", {50, 0, 1}, "Non-prompt score bins"};
  ConfigurableAxis thnConfigAxisPromptScore{"thnConfigAxisPromptScore", {50, 0, 1}, "Prompt score bins"};
  ConfigurableAxis thnConfigAxisMass{"thnConfigAxisMass", {120, 1.5848, 2.1848}, "Cand. inv-mass bins"};
  ConfigurableAxis thnConfigAxisPtB{"thnConfigAxisPtB", {1000, 0, 100}, "Cand. beauty mother pTB bins"};
  ConfigurableAxis thnConfigAxisPt{"thnConfigAxisPt", {500, 0, 50}, "Cand. pT bins"};
  ConfigurableAxis thnConfigAxisY{"thnConfigAxisY", {20, -1, 1}, "Cand. rapidity bins"};
  ConfigurableAxis thnConfigAxisOrigin{"thnConfigAxisOrigin", {3, -0.5, 2.5}, "Cand. origin type"};
  ConfigurableAxis thnConfigAxisCandType{"thnConfigAxisCandType", {6, -0.5, 5.5}, "D0 type"};
  ConfigurableAxis thnConfigAxisGenPtD{"thnConfigAxisGenPtD", {500, 0, 50}, "Gen Pt D"};
  ConfigurableAxis thnConfigAxisGenPtB{"thnConfigAxisGenPtB", {1000, 0, 100}, "Gen Pt B"};
  ConfigurableAxis thnConfigAxisNumPvContr{"thnConfigAxisNumPvContr", {200, -0.5, 199.5}, "Number of PV contributors"};
  ConfigurableAxis thnConfigAxisCent{"thnConfigAxisCent", {110, 0., 110.}, ""};
  ConfigurableAxis thnConfigAxisOccupancy{"thnConfigAxisOccupancy", {14, 0, 14000}, "axis for centrality"};
  ConfigurableAxis thnConfigAxisMinItsNCls{"thnConfigAxisMinItsNCls", {5, 3, 8}, "axis for minimum ITS NCls of candidate prongs"};
  ConfigurableAxis thnConfigAxisMinTpcNCrossedRows{"thnConfigAxisMinTpcNCrossedRows", {10, 70, 180}, "axis for minimum TPC NCls crossed rows of candidate prongs"};
  ConfigurableAxis thnConfigAxisIR{"thnConfigAxisIR", {5000, 0, 500}, "Interaction rate (kHz)"};
  ConfigurableAxis thnConfigAxisGapType{"thnConfigAxisGapType", {7, -1.5, 5.5}, "axis for UPC gap type (see TrueGap enum in o2::aod::sgselector)"};
  ConfigurableAxis thnConfigAxisFT0{"thnConfigAxisFT0", {1001, -1.5, 999.5}, "axis for FT0 amplitude (a.u.)"};
  ConfigurableAxis thnConfigAxisFV0A{"thnConfigAxisFV0A", {2001, -1.5, 1999.5}, "axis for FV0-A amplitude (a.u.)"};
  ConfigurableAxis thnConfigAxisFDD{"thnConfigAxisFDD", {200, 0., 4000.}, "axis for FDD amplitude (a.u.)"};
  ConfigurableAxis thnConfigAxisZN{"thnConfigAxisZN", {510, -1.5, 49.5}, "axis for ZN energy (a.u.)"};
  ConfigurableAxis thnConfigAxisTimeZN{"thnConfigAxisTimeZN", {700, -35., 35.}, "axis for ZN energy (a.u.)"};
  ConfigurableAxis thnConfigAxisEtaProng{"thnConfigAxisEtaProng", {200, -1., 1.}, "axis for eta of D0 prongs"};

  HistogramRegistry registry{"registry"};

  
  void init(InitContext&)
  {
    std::array<bool, 14> doprocess{doprocessDataWithDCAFitterN, doprocessDataWithDCAFitterNCent, doprocessDataWithKFParticle, doprocessMcWithDCAFitterN, doprocessMcWithDCAFitterNCent, doprocessMcWithKFParticle, doprocessDataWithDCAFitterNMl, doprocessDataWithDCAFitterNMlCent, doprocessDataWithKFParticleMl, doprocessMcWithDCAFitterNMl, doprocessMcWithDCAFitterNMlCent, doprocessMcWithKFParticleMl, doprocessDataWithDCAFitterNWithUpc, doprocessDataWithDCAFitterNMlWithUpc};
    if ((std::accumulate(doprocess.begin(), doprocess.end(), 0)) == 0) {
      LOGP(fatal, "At least one process function should be enabled at a time.");
    }
    if ((doprocessDataWithDCAFitterN || doprocessDataWithDCAFitterNCent || doprocessMcWithDCAFitterN || doprocessMcWithDCAFitterNCent || doprocessDataWithDCAFitterNMl || doprocessDataWithDCAFitterNMlCent || doprocessMcWithDCAFitterNMl || doprocessMcWithDCAFitterNMlCent) && (doprocessDataWithKFParticle || doprocessMcWithKFParticle || doprocessDataWithKFParticleMl || doprocessMcWithKFParticleMl)) {
      LOGP(fatal, "DCAFitterN and KFParticle can not be enabled at a time.");
    }
    if ((storeCentrality || storeOccupancyAndIR) && !(doprocessDataWithDCAFitterNCent || doprocessMcWithDCAFitterNCent || doprocessDataWithDCAFitterNMlCent || doprocessMcWithDCAFitterNMlCent || doprocessDataWithDCAFitterNWithUpc || doprocessDataWithDCAFitterNMlWithUpc)) {
      LOGP(fatal, "Can't enable the storeCentrality and storeOccupancy without cent process or UPC process");
    }
    if ((storeZdcEnergy || storeZdcTime) && !(doprocessDataWithDCAFitterNWithUpc || doprocessDataWithDCAFitterNMlWithUpc)) {
      LOGP(fatal, "Can't enable the storeZdcEnergy and storeZdcTime without UPC process");
    }

    auto vbins = static_cast<std::vector<double>>(binsPt);

    if (doprocessDataWithDCAFitterN || 
        doprocessDataWithDCAFitterNCent || 
        doprocessDataWithKFParticle || 
        doprocessDataWithDCAFitterNMl || 
        doprocessDataWithDCAFitterNMlCent || 
        doprocessDataWithKFParticleMl) {
      registry.add("hTccInputs", "Input counts;counter;count", {HistType::kTH1D, {{3, -0.5, 2.5}}});
      registry.add("hCollisionsData", "Input collisions in processData;Counter;Collisions", {HistType::kTH1D, {{1, -0.5, 0.5}}});
      registry.add("hTccDstarFlow", "D* selection for pairing;stage;count", {HistType::kTH1D, {{4, -0.5, 3.5}}});
      registry.add("hTccPairFlow", "D0-D* pairing selections;stage;count", {HistType::kTH1D, {{5, -0.5, 4.5}}});
      registry.add("hMassTcc", "Selected reconstructed D0-Dstar pairs;M(D^{0}D*) (GeV/c^{2});Entries", {HistType::kTH1F, {{1300, 3., 16.}}});
      registry.add("hPtTcc", "Selected D0-D* pairs; #it{p}_{T}(D^{0}D*) (GeV/#it{c});entries", {HistType::kTH1F, {{200, 0., 100.}}});
      registry.add("hMassVsPtTcc", "Selected reconstructed D0-Dstar pairs;M(D^{0}D*) (GeV/c^{2});p_{T} (GeV/c)", {HistType::kTH2F, {{1300, 3., 16.}, {200, 0., 100.}}});
    }

    if (doprocessMcWithDCAFitterN ||
        doprocessMcWithDCAFitterNCent ||
        doprocessMcWithKFParticle ||
        doprocessMcWithDCAFitterNMl ||
        doprocessMcWithDCAFitterNMlCent ||
        doprocessMcWithKFParticleMl) {
    registry.add("hCollisionsMcReco", "Input reconstructed collisions in processMc;Counter;Collisions", {HistType::kTH1D, {{1, -0.5, 0.5}}});
    registry.add("hMassD0InSelectedRecoPairs", "D^{0} in reconstructed pairs;Mass (GeV/#it{c}^{2});Pairs", HistType::kTH1D, {{500, 1.4, 2.4}});
    registry.add("hPtD0InSelectedRecoPairs", "D^{0} in reconstructed pairs;#it{p}_{T} (GeV/#it{c});Pairs", HistType::kTH1D, {{200, 0., 100.}});
    registry.add("hEtaD0InSelectedRecoPairs", "D^{0} in reconstructed pairs;#eta;Pairs", HistType::kTH1D, {{100, -2., 2.}});
    registry.add("hYD0InSelectedRecoPairs", "D^{0} in reconstructed pairs;Rapidity;Pairs", HistType::kTH1D, {{100, -2., 2.}});
    registry.add("hMassDstarInSelectedRecoPairs", "D* in reconstructed pairs;Mass (GeV/#it{c}^{2});Pairs", HistType::kTH1D, {{600, 1.5, 2.7}});
    registry.add("hPtDstarInSelectedRecoPairs", "D* in reconstructed pairs;#it{p}_{T} (GeV/#it{c});Pairs", HistType::kTH1D, {{200, 0., 100.}});
    registry.add("hEtaDstarInSelectedRecoPairs", "D* in reconstructed pairs;#eta;Pairs", HistType::kTH1D, {{100, -2., 2.}});
    registry.add("hYDstarInSelectedRecoPairs", "D* in reconstructed pairs;Rapidity;Pairs", HistType::kTH1D, {{100, -2., 2.}});
    registry.add("hMassD0InMatchedRecoPairs", "D^{0} in truth-matched reconstructed pairs;Mass (GeV/#it{c}^{2});Pairs", HistType::kTH1D, {{500, 1.4, 2.4}});
    registry.add("hPtD0InMatchedRecoPairs", "D^{0} in truth-matched reconstructed pairs;#it{p}_{T} (GeV/#it{c});Pairs", HistType::kTH1D, {{200, 0., 100.}});
    registry.add("hEtaD0InMatchedRecoPairs", "D^{0} in truth-matched reconstructed pairs;#eta;Pairs", HistType::kTH1D, {{100, -2., 2.}});
    registry.add("hYD0InMatchedRecoPairs", "D^{0} in truth-matched reconstructed pairs;Rapidity;Pairs", HistType::kTH1D, {{100, -2., 2.}});
    registry.add("hMassDstarInMatchedRecoPairs", "D* in truth-matched reconstructed pairs;Mass (GeV/#it{c}^{2});Pairs", HistType::kTH1D, {{600, 1.5, 2.7}});
    registry.add("hPtDstarInMatchedRecoPairs", "D* in truth-matched reconstructed pairs;#it{p}_{T} (GeV/#it{c});Pairs", HistType::kTH1D, {{200, 0., 100.}});
    registry.add("hEtaDstarInMatchedRecoPairs", "D* in truth-matched reconstructed pairs;#eta;Pairs", HistType::kTH1D, {{100, -2., 2.}});
    registry.add("hYDstarInMatchedRecoPairs", "D* in truth-matched reconstructed pairs;Rapidity;Pairs", HistType::kTH1D, {{100, -2., 2.}});
   
    registry.add("hMassD0RecoSelected", "Selected reconstructed D^{0} and #bar{D}^{0};M(K#pi) (GeV/c^{2});Selected hypotheses", HistType::kTH1F, {{500, 1.4, 2.4}});
    registry.add("hTccPairFlowMc", "Reconstructed MC selection flow;Stage;Count", {HistType::kTH1D, {{8, 0.5, 8.5}}});
    registry.add("hMassDstarRecoSelected", "Selected reconstructed D*^{#pm};M(K#pi#pi_{s}) (GeV/c^{2});Candidates", HistType::kTH1F, {{600, 1.5, 2.7}});
    registry.add("hTccPairFlowMcMatched", "Truth-matched reconstructed D^{0}D* cut flow;Stage;Matched pairs", HistType::kTH1D, {{4, 0.5, 4.5}});
    registry.add("hMassTcc", "Selected reconstructed D0-Dstar pairs;M(D^{0}D*) (GeV/c^{2});Entries", {HistType::kTH1F, {{1300, 3., 16.}}});
    registry.add("hPtTcc", "Selected D0-D* pairs; #it{p}_{T}(D^{0}D*) (GeV/#it{c});entries", {HistType::kTH1F, {{200, 0., 100.}}});
    registry.add("hMassVsPtTcc", "Selected reconstructed D0-Dstar pairs;M(D^{0}D*) (GeV/c^{2});p_{T} (GeV/c)", {HistType::kTH2F, {{1300, 3., 16.}, {200, 0., 100.}}});
    registry.add("hMassD0VsMassDstarRecoPairs", "Selected reconstructed D^{0}D* pairs;M(D*) (GeV/#it{c}^{2});M(D^{0}) (GeV/#it{c}^{2})", HistType::kTH2F, {{300, 1.30, 2.80}, {250, 1.25, 2.50}});
    registry.add("hPtRecSig", " D^{0} D^{*} candidates (matched); #it{p}_{T}^{rec.} (GeV/#it{c}); entries", {HistType::kTH1F, {{200, 0., 100.}}});
    registry.add("hMcPairTruthStatus", "Selected reconstructed pairs;Truth-match category;Hypotheses", HistType::kTH1F, {{4, -0.5, 3.5}});
    registry.add("hMassD0GenSelected", "Selected generated D^{0} and #bar{D}^{0};M(D^{0}) (GeV/c^{2});Particles", HistType::kTH1F, {{500, 1.4, 2.4}});
    registry.add("hMassDstarGenSelected", "Selected generated D*^{#pm};M(D*) (GeV/c^{2});Particles", HistType::kTH1F, {{600, 1.5, 2.7}});
    registry.add("hMassD0DstarGen", "Selected generated D0-Dstar pairs;#it{M}(D^{0}D*) (GeV/#it{c}^{2});Pairs", {HistType::kTH1D, {{1200, 3.6, 15.6}}});
    registry.add("hPtD0DstarGen", "Selected generated D0-Dstar pairs;#it{p}_{T} (GeV/#it{c});Pairs", {HistType::kTH1D, {{200, 0., 100.}}});
    registry.add("hMassVsPtD0DstarGen", "Selected generated D0-Dstar pairs;#it{M}(D^{0}D*) (GeV/#it{c}^{2});#it{p}_{T} (GeV/#it{c})", {HistType::kTH2D, {{1200, 3.6, 15.6}, {200, 0., 100.}}});
    registry.add("hPtD0InSelectedGenPairs", "Independent D0 in selected generated pairs;#it{p}_{T}(D^{0}) (GeV/#it{c});Pairs", {HistType::kTH1D, {{200, 0., 100.}}}); 
    registry.add("hPtDstarInSelectedGenPairs", "Dstar in selected generated pairs;#it{p}_{T}(D*) (GeV/#it{c});Pairs", {HistType::kTH1D, {{200, 0., 100.}}});
    registry.add("hDeltaEtaGenPairs", "Selected generated D0-Dstar pairs;#Delta#eta = #eta(D^{0}) - #eta(D*);Pairs", {HistType::kTH1D, {{200, -2., 2.}}});
    registry.add("hDeltaPhiGenPairs", "Selected generated D0-Dstar pairs;#Delta#varphi = #varphi(D^{0}) - #varphi(D*) (rad);Pairs", {HistType::kTH1D, {{64, -0.5 * o2::constants::math::PI, 1.5 * o2::constants::math::PI}}});
    registry.add("hDeltaPhiVsDeltaEtaGenPairs", "Selected generated D0-Dstar pairs;#Delta#varphi (rad); #Delta#eta;", {HistType::kTH2D, {{64, -0.5 * o2::constants::math::PI, 1.5 * o2::constants::math::PI}, {200, -2., 2.}}});
    registry.add("hTccPairFlowGen", "Generated D0-Dstar pair cut flow;Stage;Pairs", {HistType::kTH1D, {{7, 0.5, 7.5}}});
    registry.add("hTccGenToRecoFlow", "Generated pairs through reconstruction;Stage;Generated pairs", HistType::kTH1D, {{11, 0.5, 11.5}});
    registry.add("hTccRecoEfficiencyVsPt", "D^{0}D* reconstruction and selection efficiency in daughter acceptance;Generated pair #it{p}_{T} (GeV/#it{c});Efficiency", HistType::kTProfile, {{50, 0., 100.}});
       
    
    registry.add("hCollisionsMcGen", "Input generated collisions in processMc;Counter;Collisions", {HistType::kTH1D, {{1, -0.5, 0.5}}});

    registry.add("hMassD0InSelectedGenPairs", "D^{0} in generated pairs;Mass (GeV/#it{c}^{2});Pairs", HistType::kTH1D, {{500, 1.4, 2.4}});
    registry.add("hEtaD0InSelectedGenPairs", "D^{0} in generated pairs;#eta;Pairs", HistType::kTH1D, {{100, -2., 2.}});
    registry.add("hYD0InSelectedGenPairs", "D^{0} in generated pairs;Rapidity;Pairs", HistType::kTH1D, {{100, -2., 2.}});

    registry.add("hMassDstarInSelectedGenPairs", "D* in generated pairs;Mass (GeV/#it{c}^{2});Pairs", HistType::kTH1D, {{600, 1.5, 2.7}});
    registry.add("hEtaDstarInSelectedGenPairs", "D* in generated pairs;#eta;Pairs", HistType::kTH1D, {{100, -2., 2.}});
    registry.add("hYDstarInSelectedGenPairs", "D* in generated pairs;Rapidity;Pairs", HistType::kTH1D, {{100, -2., 2.}});

    auto* pairTruthAxis = registry.get<TH1>(HIST("hMcPairTruthStatus"))->GetXaxis();
    pairTruthAxis->SetBinLabel(1, "Neither matched");
    pairTruthAxis->SetBinLabel(2, "Only D^{0} matched");
    pairTruthAxis->SetBinLabel(3, "Only D* matched");
    pairTruthAxis->SetBinLabel(4, "Both matched");
    
    auto* genToRecoAxis = registry.get<TH1>(HIST("hTccGenToRecoFlow"))->GetXaxis();
    const std::array<const char*, 11> genToRecoLabels{
      "Generated in daughter acceptance", "All five reco tracks", "Standalone D0 in skim",
      "Both mesons in skim", "Standalone D0 candidate", "Both reco candidates",
      "Same reco collision", "D* selected", "Correct D0 hypothesis selected",
      "Pair rapidity", "Both MC match flags"};
    for (std::size_t i = 0; i < genToRecoLabels.size(); ++i) {
      genToRecoAxis->SetBinLabel(static_cast<int>(i + 1), genToRecoLabels[i]);
    }

    auto* genPairFlowAxis = registry.get<TH1>(HIST("hTccPairFlowGen"))->GetXaxis();
    genPairFlowAxis->SetBinLabel(1, "Same collision");
    genPairFlowAxis->SetBinLabel(2, "Independent D0");
    genPairFlowAxis->SetBinLabel(3, "Decay channels");
    genPairFlowAxis->SetBinLabel(4, "Distinct daughters");
    genPairFlowAxis->SetBinLabel(5, "Rapidity");
    genPairFlowAxis->SetBinLabel(6, "Meson eta");
    genPairFlowAxis->SetBinLabel(7, "All five daughters |#eta| < 0.9");

    auto* recoFlowAxis = registry.get<TH1>(HIST("hTccPairFlowMc"))->GetXaxis();
    recoFlowAxis->SetBinLabel(1, "Dstar input");
    recoFlowAxis->SetBinLabel(2, "Dstar selected");
    recoFlowAxis->SetBinLabel(3, "Soft-pion charge");
    recoFlowAxis->SetBinLabel(4, "Same-collision pairs");
    recoFlowAxis->SetBinLabel(5, "D0 decay flag");
    recoFlowAxis->SetBinLabel(6, "D0 selection");
    recoFlowAxis->SetBinLabel(7, "Distinct tracks");
    recoFlowAxis->SetBinLabel(8, "Rapidity hypotheses");

    auto* matchedPairAxis = registry.get<TH1>(HIST("hTccPairFlowMcMatched"))->GetXaxis();
    matchedPairAxis->SetBinLabel(1, "Same reco collision");
    matchedPairAxis->SetBinLabel(2, "Distinct tracks");
    matchedPairAxis->SetBinLabel(3, "Correct D0 hypothesis selected");
    matchedPairAxis->SetBinLabel(4, "Pair rapidity");
    }

    //Registering Histograms for checking cuts
    if (doprocessMcWithDCAFitterN || doprocessMcWithDCAFitterNCent || doprocessMcWithKFParticle ||
    doprocessMcWithDCAFitterNMl || doprocessMcWithDCAFitterNMlCent || doprocessMcWithKFParticleMl) {

      const AxisSpec axisPtD0QA{vbins, "D^{0} p_{T} (GeV/c)"};
      const AxisSpec axisPtDstarQA{hf_cuts_dstar_to_d0_pi::vecBinsPt, "D* p_{T} (GeV/c)"};
      const AxisSpec axisPtD0FromDstarQA{hf_cuts_d0_to_pi_k::vecBinsPt, "D^{0} daughter p_{T} (GeV/c)"};

      // Standalone D0: signal and background.
      registry.add("QA/D0/Sig/ptD0", "Truth-matched D^{0} before selection;D^{0} p_{T} (GeV/c);Candidates", HistType::kTH1F, {axisPtD0QA});
      registry.add("QA/D0/Sig/ptD0Selected", "Truth-matched D^{0} after selection;D^{0} p_{T} (GeV/c);Candidates", HistType::kTH1F, {axisPtD0QA});
      
      registry.add("QA/D0/Sig/m", "D^{0} signal;|M(K#pi)-m_{D^{0}}| (GeV/c^{2});D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 0.75}, axisPtD0QA});
      registry.add("QA/D0/Bkg/m", "D^{0} background;|M(K#pi)-m_{D^{0}}| (GeV/c^{2});D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 0.75}, axisPtD0QA});

      registry.add("QA/D0/Sig/DCA", "D^{0} signal;|DCA_{xy}(D^{0})| (cm);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 0.25}, axisPtD0QA});
      registry.add("QA/D0/Bkg/DCA", "D^{0} background;|DCA_{xy}(D^{0})| (cm);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 0.25}, axisPtD0QA});

      registry.add("QA/D0/Sig/cosThetaStar", "D^{0} signal;|cos #theta*|;D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{100, 0., 1.001}, axisPtD0QA});
      registry.add("QA/D0/Bkg/cosThetaStar", "D^{0} background;|cos #theta*|;D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{100, 0., 1.001}, axisPtD0QA});

      registry.add("QA/D0/Sig/ptK", "D^{0} signal;Kaon p_{T} (GeV/c);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{200, 0., 20.}, axisPtD0QA});
      registry.add("QA/D0/Bkg/ptK", "D^{0} background;Kaon p_{T} (GeV/c);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{200, 0., 20.}, axisPtD0QA});

      registry.add("QA/D0/Sig/ptPi", "D^{0} signal;Pion p_{T} (GeV/c);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{200, 0., 20.}, axisPtD0QA});
      registry.add("QA/D0/Bkg/ptPi", "D^{0} background;Pion p_{T} (GeV/c);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{200, 0., 20.}, axisPtD0QA});

      registry.add("QA/D0/Sig/d0K", "D^{0} signal;|d_{0}(K)| (cm);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 0.5}, axisPtD0QA});
      registry.add("QA/D0/Bkg/d0K", "D^{0} background;|d_{0}(K)| (cm);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 0.5}, axisPtD0QA});

      registry.add("QA/D0/Sig/d0pi", "D^{0} signal;|d_{0}(#pi)| (cm);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 0.5}, axisPtD0QA});
      registry.add("QA/D0/Bkg/d0pi", "D^{0} background;|d_{0}(#pi)| (cm);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 0.5}, axisPtD0QA});

      registry.add("QA/D0/Sig/d0d0", "D^{0} signal;d_{0,0} d_{0,1} (cm^{2});D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{300, -0.03, 0.03}, axisPtD0QA});
      registry.add("QA/D0/Bkg/d0d0", "D^{0} background;d_{0,0} d_{0,1} (cm^{2});D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{300, -0.03, 0.03}, axisPtD0QA});

      registry.add("QA/D0/Sig/cpa", "D^{0} signal;cos pointing angle;D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{220, -1.001, 1.001}, axisPtD0QA});
      registry.add("QA/D0/Bkg/cpa", "D^{0} background;cos pointing angle;D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{220, -1.001, 1.001}, axisPtD0QA});

      registry.add("QA/D0/Sig/cpaXY", "D^{0} signal;cos pointing angle in xy;D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{220, -1.001, 1.001}, axisPtD0QA});
      registry.add("QA/D0/Bkg/cpaXY", "D^{0} background;cos pointing angle in xy;D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{220, -1.001, 1.001}, axisPtD0QA});

      registry.add("QA/D0/Sig/normDecLenXY", "D^{0} signal;L_{xy}/#sigma(L_{xy});D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 100.}, axisPtD0QA});
      registry.add("QA/D0/Bkg/normDecLenXY", "D^{0} background;L_{xy}/#sigma(L_{xy});D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 100.}, axisPtD0QA});

      registry.add("QA/D0/Sig/decLen", "D^{0} signal;Decay length (cm);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 2.}, axisPtD0QA});
      registry.add("QA/D0/Bkg/decLen", "D^{0} background;Decay length (cm);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 2.}, axisPtD0QA});

      registry.add("QA/D0/Sig/decLenXY", "D^{0} signal;L_{xy} (cm);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 2.}, axisPtD0QA});
      registry.add("QA/D0/Bkg/decLenXY", "D^{0} background;L_{xy} (cm);D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 2.}, axisPtD0QA});

      registry.add("QA/D0/Sig/normDauIPXY", "D^{0} signal;Smaller daughter |d_{0}/#sigma(d_{0})|;D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{200, 0., 40.}, axisPtD0QA});
      registry.add("QA/D0/Bkg/normDauIPXY", "D^{0} background;Smaller daughter |d_{0}/#sigma(d_{0})|;D^{0} p_{T} (GeV/c)", HistType::kTH2F, {{200, 0., 40.}, axisPtD0QA});

      // Dstar: signal and background.
      registry.add("QA/Dstar/Sig/ptDstar", "D* signal;D* p_{T} (GeV/c);Candidates", HistType::kTH1F, {{240, 0., 60.}});
      registry.add("QA/Dstar/Bkg/ptDstar", "D* background;D* p_{T} (GeV/c);Candidates", HistType::kTH1F, {{240, 0., 60.}});

      registry.add("QA/Dstar/Sig/deltaM", "D* signal;|M(K#pi#pi_{s})-M(K#pi)| (GeV/c^{2});D* p_{T} (GeV/c)", HistType::kTH2F, {{400, 0.12, 0.32}, axisPtDstarQA});
      registry.add("QA/Dstar/Bkg/deltaM", "D* background;|M(K#pi#pi_{s})-M(K#pi)| (GeV/c^{2});D* p_{T} (GeV/c)", HistType::kTH2F, {{400, 0.12, 0.32}, axisPtDstarQA});

      registry.add("QA/Dstar/Sig/ptSoftPi", "D* signal;Soft-pion p_{T} (GeV/c);D* p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 2.5}, axisPtDstarQA});
      registry.add("QA/Dstar/Bkg/ptSoftPi", "D* background;Soft-pion p_{T} (GeV/c);D* p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 2.5}, axisPtDstarQA});

      registry.add("QA/Dstar/Sig/d0SoftPi", "D* signal;Soft-pion |d_{0}| (cm);D* p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 0.5}, axisPtDstarQA});
      registry.add("QA/Dstar/Bkg/d0SoftPi", "D* background;Soft-pion |d_{0}| (cm);D* p_{T} (GeV/c)", HistType::kTH2F, {{250, 0., 0.5}, axisPtDstarQA});

      registry.add("QA/Dstar/Sig/d0SoftPiNormalised", "D* signal;Soft-pion |d_{0}/#sigma(d_{0})|;D* p_{T} (GeV/c)", HistType::kTH2F, {{240, 0., 60.}, axisPtDstarQA});
      registry.add("QA/Dstar/Bkg/d0SoftPiNormalised", "D* background;Soft-pion |d_{0}/#sigma(d_{0})|;D* p_{T} (GeV/c)", HistType::kTH2F, {{240, 0., 60.}, axisPtDstarQA});
    
      //D0 from Dstar: Signal and Backrgound  
      registry.add("QA/D0FromDstar/Sig/m", "D^{0} in matched D*;|M(K#pi)-m_{D^{0}}| (GeV/c^{2})", HistType::kTH2F, {{250, 0., 0.75}, axisPtDstarQA});
      registry.add("QA/D0FromDstar/Bkg/m", "D^{0} in background D*;|M(K#pi)-m_{D^{0}}| (GeV/c^{2})", HistType::kTH2F, {{250, 0., 0.75}, axisPtDstarQA});

      registry.add("QA/D0FromDstar/Sig/DCA", "D^{0} in matched D*;|DCA_{xy}(D^{0})| (cm)", HistType::kTH2F, {{250, 0., 0.25}, axisPtD0FromDstarQA});
      registry.add("QA/D0FromDstar/Bkg/DCA", "D^{0} in background D*;|DCA_{xy}(D^{0})| (cm)", HistType::kTH2F, {{250, 0., 0.25}, axisPtD0FromDstarQA});

      registry.add("QA/D0FromDstar/Sig/cosThetaStar", "D^{0} in matched D*;|cos #theta*|", HistType::kTH2F, {{100, 0., 1.001}, axisPtDstarQA});
      registry.add("QA/D0FromDstar/Bkg/cosThetaStar", "D^{0} in background D*;|cos #theta*|", HistType::kTH2F, {{100, 0., 1.001}, axisPtDstarQA});

      registry.add("QA/D0FromDstar/Sig/ptK", "D^{0} in matched D*;Kaon p_{T} (GeV/c)", HistType::kTH2F, {{200, 0., 20.}, axisPtDstarQA});
      registry.add("QA/D0FromDstar/Bkg/ptK", "D^{0} in background D*;Kaon p_{T} (GeV/c)", HistType::kTH2F, {{200, 0., 20.}, axisPtDstarQA});

      registry.add("QA/D0FromDstar/Sig/ptPi", "D^{0} in matched D*;Pion p_{T} (GeV/c)", HistType::kTH2F, {{200, 0., 20.}, axisPtDstarQA});
      registry.add("QA/D0FromDstar/Bkg/ptPi", "D^{0} in background D*;Pion p_{T} (GeV/c)", HistType::kTH2F, {{200, 0., 20.}, axisPtDstarQA});

      registry.add("QA/D0FromDstar/Sig/d0K", "D^{0} in matched D*;|d_{0}(K)| (cm)", HistType::kTH2F, {{250, 0., 0.5}, axisPtDstarQA});
      registry.add("QA/D0FromDstar/Bkg/d0K", "D^{0} in background D*;|d_{0}(K)| (cm)", HistType::kTH2F, {{250, 0., 0.5}, axisPtDstarQA});

      registry.add("QA/D0FromDstar/Sig/d0pi", "D^{0} in matched D*;|d_{0}(#pi)| (cm)", HistType::kTH2F, {{250, 0., 0.5}, axisPtDstarQA});
      registry.add("QA/D0FromDstar/Bkg/d0pi", "D^{0} in background D*;|d_{0}(#pi)| (cm)", HistType::kTH2F, {{250, 0., 0.5}, axisPtDstarQA});

      registry.add("QA/D0FromDstar/Sig/d0d0", "D^{0} in matched D*;d_{0,0} d_{0,1} (cm^{2})", HistType::kTH2F, {{300, -0.03, 0.03}, axisPtD0FromDstarQA});
      registry.add("QA/D0FromDstar/Bkg/d0d0", "D^{0} in background D*;d_{0,0} d_{0,1} (cm^{2})", HistType::kTH2F, {{300, -0.03, 0.03}, axisPtD0FromDstarQA});

      registry.add("QA/D0FromDstar/Sig/cpa", "D^{0} in matched D*;cos pointing angle", HistType::kTH2F, {{220, -1.001, 1.001}, axisPtD0FromDstarQA});
      registry.add("QA/D0FromDstar/Bkg/cpa", "D^{0} in background D*;cos pointing angle", HistType::kTH2F, {{220, -1.001, 1.001}, axisPtD0FromDstarQA});

      registry.add("QA/D0FromDstar/Sig/cpaXY", "D^{0} in matched D*;cos pointing angle in xy", HistType::kTH2F, {{220, -1.001, 1.001}, axisPtD0FromDstarQA});
      registry.add("QA/D0FromDstar/Bkg/cpaXY", "D^{0} in background D*;cos pointing angle in xy", HistType::kTH2F, {{220, -1.001, 1.001}, axisPtD0FromDstarQA});

      registry.add("QA/D0FromDstar/Sig/normDecLenXY", "D^{0} in matched D*;L_{xy}/#sigma(L_{xy})", HistType::kTH2F, {{250, 0., 100.}, axisPtD0FromDstarQA});
      registry.add("QA/D0FromDstar/Bkg/normDecLenXY", "D^{0} in background D*;L_{xy}/#sigma(L_{xy})", HistType::kTH2F, {{250, 0., 100.}, axisPtD0FromDstarQA});

      registry.add("QA/D0FromDstar/Sig/decLen", "D^{0} in matched D*;Decay length (cm)", HistType::kTH2F, {{250, 0., 2.}, axisPtD0FromDstarQA});
      registry.add("QA/D0FromDstar/Bkg/decLen", "D^{0} in background D*;Decay length (cm)", HistType::kTH2F, {{250, 0., 2.}, axisPtD0FromDstarQA});

      registry.add("QA/D0FromDstar/Sig/decLenXY", "D^{0} in matched D*;L_{xy} (cm)", HistType::kTH2F, {{250, 0., 2.}, axisPtD0FromDstarQA});
      registry.add("QA/D0FromDstar/Bkg/decLenXY", "D^{0} in background D*;L_{xy} (cm)", HistType::kTH2F, {{250, 0., 2.}, axisPtD0FromDstarQA});

      registry.add("QA/D0FromDstar/Sig/normDauIPXY", "D^{0} in matched D*;Smaller daughter |d_{0}/#sigma(d_{0})|", HistType::kTH2F, {{200, 0., 40.}, axisPtD0FromDstarQA});
      registry.add("QA/D0FromDstar/Bkg/normDauIPXY", "D^{0} in background D*;Smaller daughter |d_{0}/#sigma(d_{0})|", HistType::kTH2F, {{200, 0., 40.}, axisPtD0FromDstarQA});
    }
    
    const AxisSpec thnAxisMass{thnConfigAxisMass, "inv. mass (#pi K) (GeV/#it{c}^{2})"};
    const AxisSpec thnAxisPt{thnConfigAxisPt, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec thnAxisPtB{thnConfigAxisPtB, "#it{p}_{T}^{B} (GeV/#it{c})"};
    const AxisSpec thnAxisY{thnConfigAxisY, "y"};
    const AxisSpec thnAxisOrigin{thnConfigAxisOrigin, "Origin"};
    const AxisSpec thnAxisCandType{thnConfigAxisCandType, "D0 type"};
    const AxisSpec thnAxisGenPtD{thnConfigAxisGenPtD, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec thnAxisGenPtB{thnConfigAxisGenPtB, "#it{p}_{T}^{B} (GeV/#it{c})"};
    const AxisSpec thnAxisNumPvContr{thnConfigAxisNumPvContr, "Number of PV contributors"};
    const AxisSpec thnAxisCent{thnConfigAxisCent, "Centrality"};
    const AxisSpec thnAxisOccupancy{thnConfigAxisOccupancy, "Occupancy"};
    const AxisSpec thnAxisMinItsNCls{thnConfigAxisMinItsNCls, "Minimum ITS cluster found"};
    const AxisSpec thnAxisMinTpcNCrossedRows{thnConfigAxisMinTpcNCrossedRows, "Minimum TPC crossed rows"};
    const AxisSpec thnAxisIR{thnConfigAxisIR, "Interaction rate"};
    const AxisSpec thnAxisGapType{thnConfigAxisGapType, "Gap type"};
    const AxisSpec thnAxisFT0A{thnConfigAxisFT0, "FT0-A amplitude"};
    const AxisSpec thnAxisFT0C{thnConfigAxisFT0, "FT0-C amplitude"};
    const AxisSpec thnAxisFV0A{thnConfigAxisFV0A, "FV0-A amplitude"};
    const AxisSpec thnAxisFDDA{thnConfigAxisFDD, "FDD-A amplitude"};
    const AxisSpec thnAxisFDDC{thnConfigAxisFDD, "FDD-C amplitude"};
    const AxisSpec thnAxisEnergyZNA{thnConfigAxisZN, "ZNA energy"};
    const AxisSpec thnAxisEnergyZNC{thnConfigAxisZN, "ZNC energy"};
    const AxisSpec thnAxisTimeZNA{thnConfigAxisTimeZN, "ZNA Time"};
    const AxisSpec thnAxisTimeZNC{thnConfigAxisTimeZN, "ZNC Time"};
    const AxisSpec thnAxisEtaProngs{thnConfigAxisEtaProng, "Eta of prongs"};

    if (doprocessMcWithDCAFitterN || doprocessMcWithDCAFitterNCent || doprocessMcWithKFParticle || doprocessMcWithDCAFitterNMl || doprocessMcWithDCAFitterNMlCent || doprocessMcWithKFParticleMl) {
      if (storeCentrality || storeOccupancyAndIR) {
        std::vector<AxisSpec> recoPairAxes{{1300, 3., 16., "M(D^{0}D*) (GeV/#it{c}^{2})"}, {200, 0., 100., "#it{p}_{T}(D^{0}D*) (GeV/#it{c})"}, thnAxisY};
        std::vector<AxisSpec> genPairAxes{{1300, 3., 16., "M(D^{0}D*) (GeV/#it{c}^{2})"}, {200, 0., 100., "#it{p}_{T}(D^{0}D*) (GeV/#it{c})"}, thnAxisY};
        if (storeCentrality) {
          recoPairAxes.push_back(thnAxisCent);
          recoPairAxes.push_back(thnAxisNumPvContr);
          genPairAxes.push_back(thnAxisCent);
          genPairAxes.push_back(thnAxisNumPvContr);
        }
        if (storeOccupancyAndIR) {
          recoPairAxes.push_back(thnAxisOccupancy);
          recoPairAxes.emplace_back(thnConfigAxisIR, "Interaction rate (kHz)");
          genPairAxes.push_back(thnAxisOccupancy);
        }

        registry.add("hSparseTccReco", "Selected reconstructed D0-Dstar pairs", HistType::kTHnSparseD, recoPairAxes);
        registry.add("hSparseTccGen", "Selected generated D0-Dstar pairs", HistType::kTHnSparseD, genPairAxes);
      }
      
      std::vector<AxisSpec> axesAcc = {thnAxisGenPtD, thnAxisGenPtB, thnAxisY, thnAxisOrigin, thnAxisNumPvContr};

      if (storeCentrality) {
        axesAcc.emplace_back(thnConfigAxisCent, fillEventStatus ? "Generated centrality (%)" : "Centrality");
      }
      // interaction rate only store in Data and MC Reco. Level
      if (storeOccupancyAndIR) {
        axesAcc.push_back(thnAxisOccupancy);
      }

      if (fillEventStatus) {
        if (!storeCentrality) {
          LOGP(fatal, "fillEventStatus requires storeCentrality=true.");
        }
        if (centEstimator != CentralityEstimator::FT0C && centEstimator != CentralityEstimator::FT0M) {
          LOGP(fatal, "centEstimator must be FT0C (2) or FT0M (3).");
        }
        axesAcc.emplace_back(3, -0.5, 2.5, "Reco event status (0: no reco, 1: none selected, 2: selected)");
      }
      registry.add("hSparseAcc", "Thn for generated D0 from charm and beauty", HistType::kTHnSparseD, axesAcc);
      registry.get<THnSparse>(HIST("hSparseAcc"))->Sumw2();
    }

    std::vector<AxisSpec> axes = {thnAxisMass, thnAxisPt, thnAxisY, thnAxisCandType};
    if (doprocessMcWithDCAFitterN || doprocessMcWithDCAFitterNCent || doprocessMcWithKFParticle || doprocessMcWithDCAFitterNMl || doprocessMcWithDCAFitterNMlCent || doprocessMcWithKFParticleMl) {
      axes.push_back(thnAxisPtB);
      axes.push_back(thnAxisOrigin);
    }
    if (storeCentrality) {
      axes.push_back(thnAxisCent);
      axes.push_back(thnAxisNumPvContr);
    }
    if (storeOccupancyAndIR) {
      axes.push_back(thnAxisOccupancy);
      axes.push_back(thnAxisIR);
    }
    if (storeTrackQuality) {
      axes.push_back(thnAxisMinItsNCls);
      axes.push_back(thnAxisMinTpcNCrossedRows);
    }
    if (applyMl) {
      const AxisSpec thnAxisBkgScore{thnConfigAxisBkgScore, "BDT score bkg."};
      const AxisSpec thnAxisNonPromptScore{thnConfigAxisNonPromptScore, "BDT score non-prompt."};
      const AxisSpec thnAxisPromptScore{thnConfigAxisPromptScore, "BDT score prompt."};

      // Insert ML scores after pt (position 2) to match taskDplus structure: [mass, pt, mlScores, ...]
      if (doprocessDataWithDCAFitterNMlWithUpc) {
        axes.insert(axes.begin() + 2, thnAxisNonPromptScore);
        axes.insert(axes.begin() + 2, thnAxisPromptScore);
        axes.insert(axes.begin() + 2, thnAxisBkgScore);
      } else {
        axes.insert(axes.begin(), thnAxisPromptScore);
        axes.insert(axes.begin(), thnAxisNonPromptScore);
        axes.insert(axes.begin(), thnAxisBkgScore);
      }
    }
    if (doprocessDataWithDCAFitterNMlWithUpc || doprocessDataWithDCAFitterNWithUpc) {
      axes.push_back(thnAxisGapType);
      axes.push_back(thnAxisFT0A);
      axes.push_back(thnAxisFT0C);
      axes.push_back(thnAxisFV0A);
      axes.push_back(thnAxisFDDA);
      axes.push_back(thnAxisFDDC);
      axes.push_back(thnAxisNumPvContr);
      if (storeZdcEnergy) {
        axes.push_back(thnAxisEnergyZNA);
        axes.push_back(thnAxisEnergyZNC);
      }
      if (storeZdcTime) {
        axes.push_back(thnAxisTimeZNA);
        axes.push_back(thnAxisTimeZNC);
      }
      if (storeEtaProngs) {
        axes.push_back(thnAxisEtaProngs);
        axes.push_back(thnAxisEtaProngs);
      }
    }

    if (applyMl) {
      registry.add("hBdtScoreVsMassVsPtVsPtBVsYVsOriginVsD0Type", "Thn for D0 candidates", HistType::kTHnSparseD, axes);
      registry.get<THnSparse>(HIST("hBdtScoreVsMassVsPtVsPtBVsYVsOriginVsD0Type"))->Sumw2();
    } else {
      registry.add("hMassVsPtVsPtBVsYVsOriginVsD0Type", "Thn for D0 candidates", HistType::kTHnSparseD, axes);
      registry.get<THnSparse>(HIST("hMassVsPtVsPtBVsYVsOriginVsD0Type"))->Sumw2();
    }

    //UPC histograms
    if (doprocessDataWithDCAFitterNWithUpc || doprocessDataWithDCAFitterNMlWithUpc) {
      registry.add("hMass", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {{500, 0., 5.}, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("hMassVsPhi", "2-prong candidates vs phi;inv. mass (#pi K) (GeV/#it{c}^{2});phi (rad);entries", {HistType::kTH3F, {{120, 1.5848, 2.1848}, {vbins, "#it{p}_{T} (GeV/#it{c})"}, {32, 0, o2::constants::math::TwoPI}}});
      registry.add("hMassFinerBinning", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {{120, 1.5848, 2.1848}, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});  

      registry.add("Data/fitInfo/ampFT0A_vs_ampFT0C", "FT0-A vs FT0-C amplitude;FT0-A amplitude (a.u.);FT0-C amplitude (a.u.)", {HistType::kTH2F, {{2500, 0., 250}, {2500, 0., 250}}});
      registry.add("Data/zdc/energyZNA_vs_energyZNC", "ZNA vs ZNC common energy;E_{ZNA}^{common} (a.u.);E_{ZNC}^{common} (a.u.)", {HistType::kTH2F, {{1000, 0., 20000}, {1000, 0., 20000}}});
      registry.add("Data/zdc/timeZNA_vs_timeZNC", "ZNA vs ZNC time;ZNA Time;ZNC time", {HistType::kTH2F, {{200, -10., 10.}, {200, -10., 10.}}});
      registry.add("Data/hUpcGapAfterSelection", "UPC gap type after selection;Gap type;Counts", {HistType::kTH1F, {{7, -1.5, 5.5}}});
      registry.add("Data/hGapVsEtaTrack0", "UPC gap vs Eta;Gap type;Eta", {HistType::kTH2F, {{7, -1.5, 5.5}, {50, -1., 1.}}});
      registry.add("Data/hGapVsEtaTrack1", "UPC gap vs Eta;Gap type;Eta", {HistType::kTH2F, {{7, -1.5, 5.5}, {50, -1., 1.}}});
      registry.add("QAtracks/hEtaTrackVsGap", "", {HistType::kTH2F, {{7, -1.5, 5.5}, {100, -1.8, 1.8}}});
      registry.add("QAtracks/hPtTrackVsGap", "", {HistType::kTH2F, {{7, -1.5, 5.5}, {100, 0, 50}}});

      registry.add("Data/hTPCnSigProng0Pion_GapA", "Gap A Prong 0;P (GeV/c) ;TPC nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTPCnSigProng1Kaon_GapA", "Gap A Prong 1;P (GeV/c) ;TPC nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTPCnSigProng0Kaon_GapA", "Gap A Prong 0;P (GeV/c) ;TPC nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTPCnSigProng1Pion_GapA", "Gap A Prong 1;P (GeV/c) ;TPC nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTPCnSigProng0Pion_GapC", "Gap C Prong 0;P (GeV/c) ;TPC nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTPCnSigProng1Kaon_GapC", "Gap C Prong 1;P (GeV/c) ;TPC nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTPCnSigProng0Kaon_GapC", "Gap C Prong 0;P (GeV/c) ;TPC nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTPCnSigProng1Pion_GapC", "Gap C Prong 1;P (GeV/c) ;TPC nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});

      registry.add("Data/hTOFnSigProng0Pion_GapA", "Gap A Prong 0;P (GeV/c) ;TOF nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTOFnSigProng1Kaon_GapA", "Gap A Prong 1;P (GeV/c) ;TOF nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTOFnSigProng0Kaon_GapA", "Gap A Prong 0;P (GeV/c) ;TOF nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTOFnSigProng1Pion_GapA", "Gap A Prong 1;P (GeV/c) ;TOF nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTOFnSigProng0Pion_GapC", "Gap C Prong 0;P (GeV/c) ;TOF nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTOFnSigProng1Kaon_GapC", "Gap C Prong 1;P (GeV/c) ;TOF nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTOFnSigProng0Kaon_GapC", "Gap C Prong 0;P (GeV/c) ;TOF nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});
      registry.add("Data/hTOFnSigProng1Pion_GapC", "Gap C Prong 1;P (GeV/c) ;TOF nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {120, -6., 6.}}});

      registry.add("Data/hTpcTofnSigProng0Pion_GapA", "Gap A Prong 0;P (GeV/c) ;TpcTof nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {50, 0., 10.}}});
      registry.add("Data/hTpcTofnSigProng1Kaon_GapA", "Gap A Prong 1;P (GeV/c) ;TpcTof nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {50, 0., 10.}}});
      registry.add("Data/hTpcTofnSigProng0Kaon_GapA", "Gap A Prong 0;P (GeV/c) ;TpcTof nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {50, 0., 10.}}});
      registry.add("Data/hTpcTofnSigProng1Pion_GapA", "Gap A Prong 1;P (GeV/c) ;TpcTof nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {50, 0., 10.}}});
      registry.add("Data/hTpcTofnSigProng0Pion_GapC", "Gap C Prong 0;P (GeV/c) ;TpcTof nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {50, 0., 10.}}});
      registry.add("Data/hTpcTofnSigProng1Kaon_GapC", "Gap C Prong 1;P (GeV/c) ;TpcTof nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {50, 0., 10.}}});
      registry.add("Data/hTpcTofnSigProng0Kaon_GapC", "Gap C Prong 0;P (GeV/c) ;TpcTof nSigma Pion", {HistType::kTH2F, {{100, 0, 50}, {50, 0., 10.}}});
      registry.add("Data/hTpcTofnSigProng1Pion_GapC", "Gap C Prong 1;P (GeV/c) ;TpcTof nSigma Kaon", {HistType::kTH2F, {{100, 0, 50}, {50, 0., 10.}}});
      registry.add("Data/hGapVsRap", "UPC gap vs Eta;Gap type;Eta", {HistType::kTH2F, {{7, -1.5, 5.5}, {50, -1., 1.}}});
      // QA histograms for Event level info
      registry.add("QAevents/hPVcontrVsGap", " ;Gap ; N PV contributors", {HistType::kTH2F, {{7, -1.5, 5.5}, {800, 0., 200.}}});
      registry.add("QAevents/ampFT0AVsC_GapA", "FT0-A vs FT0-C amplitude;FT0-A amplitude (a.u.);FT0-C amplitude (a.u.) Gap A", {HistType::kTH2F, {{2500, 0., 250}, {2500, 0., 250}}});
      registry.add("QAevents/ampFT0AVsC_GapC", "FT0-A vs FT0-C amplitude;FT0-A amplitude (a.u.);FT0-C amplitude (a.u.) Gap C", {HistType::kTH2F, {{2500, 0., 250}, {2500, 0., 250}}});
      registry.add("QAevents/energyZNAvsC_GapA", "ZNA vs ZNC common energy;E_{ZNA}^{common} (a.u.);E_{ZNC}^{common} (a.u.) Gap A", {HistType::kTH2F, {{1000, 0., 20000}, {1000, 0., 20000}}});
      registry.add("QAevents/energyZNAvsC_GapC", "ZNA vs ZNC common energy;E_{ZNA}^{common} (a.u.);E_{ZNC}^{common} (a.u.) Gap A", {HistType::kTH2F, {{1000, 0., 20000}, {1000, 0., 20000}}});
      registry.add("QAevents/timeZNAvsC_GapA", "ZNA vs ZNC time;ZNA Time;ZNC time Gap A", {HistType::kTH2F, {{200, -10., 10.}, {200, -10., 10.}}});
      registry.add("QAevents/timeZNAvsC_GapC", "ZNA vs ZNC time;ZNA Time;ZNC time Gap C", {HistType::kTH2F, {{200, -10., 10.}, {200, -10., 10.}}});
      // QA histograms for tracks
      // A side gap
      registry.add("QAtracks/hTPCnSigmaPi_GapA", "Gap A;P (GeV/c) ;TPC nSigma Pi", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTPCnSigmaKa_GapA", "Gap A;P (GeV/c) ;TPC nSigma Ka", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTPCnSigmaPr_GapA", "Gap A;P (GeV/c) ;TPC nSigma Pr", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTOFnSigmaPi_GapA", "Gap A;P (GeV/c) ;TOF nSigma Pi", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTOFnSigmaKa_GapA", "Gap A;P (GeV/c) ;TOF nSigma Ka", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTOFnSigmaPr_GapA", "Gap A;P (GeV/c) ;TOF nSigma Pr", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTPCTOFnSigmaPi_GapA", "Gap A;P (GeV/c) ;TPCTOF nSigma Pi", {HistType::kTH2F, {{360, 0, 36}, {120, 0., 6.}}});
      registry.add("QAtracks/hTPCTOFnSigmaKa_GapA", "Gap A;P (GeV/c) ;TPCTOF nSigma Ka", {HistType::kTH2F, {{360, 0, 36}, {120, 0., 6.}}});
      registry.add("QAtracks/hTPCTOFnSigmaPr_GapA", "Gap A;P (GeV/c) ;TPCTOF nSigma Pr", {HistType::kTH2F, {{360, 0, 36}, {120, 0., 6.}}});

      registry.add("QAtracks/hTPCNCls_GapA", "Gap A; TPC Cls", {HistType::kTH1F, {{160, 0., 160.}}});
      registry.add("QAtracks/hTPCChi2_GapA", "Gap A; TPC chi2", {HistType::kTH1F, {{24, 0., 6.}}});
      registry.add("QAtracks/hITSNCls_GapA", "Gap A; TPC Cls", {HistType::kTH1F, {{8, -1., 7.}}});
      registry.add("QAtracks/hDCAxy_GapA", "Gap A; DCA xy", {HistType::kTH1F, {{400, -2, 2.}}});
      registry.add("QAtracks/hDCAz_GapA", "Gap A; DCA z", {HistType::kTH1F, {{400, -4, 4.}}});

      // C side gap
      registry.add("QAtracks/hTPCnSigmaPi_GapC", "Gap C;P (GeV/c) ;TPC nSigma Pi", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTPCnSigmaKa_GapC", "Gap C;P (GeV/c) ;TPC nSigma Ka", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTPCnSigmaPr_GapC", "Gap C;P (GeV/c) ;TPC nSigma Pr", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTOFnSigmaPi_GapC", "Gap C;P (GeV/c) ;TOF nSigma Pi", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTOFnSigmaKa_GapC", "Gap C;P (GeV/c) ;TOF nSigma Ka", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTOFnSigmaPr_GapC", "Gap C;P (GeV/c) ;TOF nSigma Pr", {HistType::kTH2F, {{360, 0, 36}, {120, -6., 6.}}});
      registry.add("QAtracks/hTPCTOFnSigmaPi_GapC", "Gap C;P (GeV/c) ;TPCTOF nSigma Pi", {HistType::kTH2F, {{360, 0, 36}, {120, 0, 6.}}});
      registry.add("QAtracks/hTPCTOFnSigmaKa_GapC", "Gap C;P (GeV/c) ;TPCTOF nSigma Ka", {HistType::kTH2F, {{360, 0, 36}, {120, 0., 6.}}});
      registry.add("QAtracks/hTPCTOFnSigmaPr_GapC", "Gap C;P (GeV/c) ;TPCTOF nSigma Pr", {HistType::kTH2F, {{360, 0, 36}, {120, 0., 6.}}});

      registry.add("QAtracks/hTPCNCls_GapC", "Gap C; TPC Cls", {HistType::kTH1F, {{160, 0., 160.}}});
      registry.add("QAtracks/hTPCChi2_GapC", "Gap C; TPC chi2", {HistType::kTH1F, {{24, 0., 6.}}});
      registry.add("QAtracks/hITSNCls_GapC", "Gap C; TPC Cls", {HistType::kTH1F, {{8, -1., 7.}}});
      registry.add("QAtracks/hDCAxy_GapC", "Gap C; DCA xy", {HistType::kTH1F, {{400, -2, 2.}}});
      registry.add("QAtracks/hDCAz_GapC", "Gap C; DCA z", {HistType::kTH1F, {{400, -4, 4.}}});
    }

    if (fillEventStatus && (doprocessMcWithDCAFitterN || doprocessMcWithDCAFitterNCent || doprocessMcWithKFParticle || doprocessMcWithDCAFitterNMl || doprocessMcWithDCAFitterNMlCent || doprocessMcWithKFParticleMl)) {
      hfEvSel.init(registry);
    } else {
      hfEvSel.addHistograms(registry);
    }

    ccdb->setURL(ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
  }

  //Template function: Allows processData to work with different configurations
  template <int ReconstructionType, bool ApplyMl, typename D0CandType, typename DstarCandType, typename CollType, typename BCsType>
  void processData(D0CandType const& d0Candidates,
                   DstarCandType const& dstarCandidates,
                   CollType const& collisions,
                   aod::TracksWExtra const&,
                   BCsType const&)
  {
    registry.fill(HIST("hTccInputs"), 0.);
    registry.fill(HIST("hTccInputs"), 1., static_cast<double>(d0Candidates.size()));
    registry.fill(HIST("hTccInputs"), 2., static_cast<double>(dstarCandidates.size()));
    registry.fill(HIST("hCollisionsData"), 0., static_cast<double>(collisions.size()));
    //Dstar Loop, first because its rarer
    for (const auto& dstar : dstarCandidates) {

      registry.fill(HIST("hTccDstarFlow"), 0);
      //Check if candidate is flagged as correct Dstar, if not: skip
      if (!dstar.isSelDstarToD0Pi()) {
        continue;
      }
      registry.fill(HIST("hTccDstarFlow"), 1);

      //Check if there is a soft pion; if not: skip
      const auto softPiSign = dstar.signSoftPi();
      if (softPiSign == 0){
        continue;
      }
      registry.fill(HIST("hTccDstarFlow"), 2);

      //Get D0 from Dstar's collision
      const auto d0s = d0Candidates.sliceBy(candD0PerCollision, dstar.collisionId());

      if (d0s.size() > 0) {
        registry.fill(HIST("hTccDstarFlow"), 3);
      }

      //Loop over D0
      for (const auto& d0 : d0s) {
        registry.fill(HIST("hTccPairFlow"), 0);
        //Check if D0 satisfies D0 -> K Pi flag
        if (!(d0.hfflag() & (1 << aod::hf_cand_2prong::DecayType::D0ToPiK))) {
          continue;
        }
        registry.fill(HIST("hTccPairFlow"), 1);

        //Checks if Tetraquark has right charge
        const bool isTccPlus = softPiSign > 0 && d0.isSelD0() >= selectionFlagD0;
        const bool isTccMinus = softPiSign < 0 && d0.isSelD0bar() >= selectionFlagD0bar;
        if (!isTccPlus && !isTccMinus) {
          continue;
        }
        registry.fill(HIST("hTccPairFlow"), 2);

        //Checks if no tracks overlap
        if (d0.prong0Id() == dstar.prong0Id() ||
          d0.prong0Id() == dstar.prong1Id() ||
          d0.prong0Id() == dstar.prongPiId() ||
          d0.prong1Id() == dstar.prong0Id() ||
          d0.prong1Id() == dstar.prong1Id() ||
          d0.prong1Id() == dstar.prongPiId()) {
            continue;
          }
          registry.fill(HIST("hTccPairFlow"), 3);
        
        //Get D0 mass
        double massD0;

        //Ternary expression, we know if we have D0 or D0bar from charge of Tcc
        if constexpr (ReconstructionType == aod::hf_cand::VertexerType::KfParticle){
          massD0 = isTccPlus ? d0.kfGeoMassD0() : d0.kfGeoMassD0bar();
        }
        else {
          massD0 = isTccPlus ? HfHelper::invMassD0ToPiK(d0) : HfHelper::invMassD0barToKPi(d0);
        }

        //Get D* mass
        const double massDstar = isTccPlus ? dstar.invMassDstar() : dstar.invMassAntiDstar();

        //Get three momenta
        const auto pD0 = d0.pVector();
        const auto pDstar = dstar.pVector();

        //Get four-momenta
        const ROOT::Math::PxPyPzMVector fourVectorD0(pD0[0], pD0[1], pD0[2], massD0);
        const ROOT::Math::PxPyPzMVector fourVectorDstar(pDstar[0], pDstar[1], pDstar[2], massDstar);

        const auto fourVectorTcc = fourVectorD0 + fourVectorDstar; //Tcc 4 momentum

        const double massTcc = fourVectorTcc.M(); //Tcc mass from 4-vector
        const double ptTcc = fourVectorTcc.Pt(); //Tcc pT from 4-vector
        const double yTcc = fourVectorTcc.Rapidity(); //Tcc rapidity from 4-vector

        //Rapidity cut for TCC
        if (yTccRecoMax >= 0. && std::abs(yTcc) > yTccRecoMax){
          continue;
        }
        registry.fill(HIST("hTccPairFlow"), 4);

        //Fills histograms
        registry.fill(HIST("hMassTcc"), massTcc);
        registry.fill(HIST("hPtTcc"), ptTcc);
        registry.fill(HIST("hMassVsPtTcc"), massTcc, ptTcc);

      }


    }
  }


  template <bool FillMl, typename CollType, typename CandType, typename BCsType>
  void runAnalysisPerCollisionDataWithUpc(CollType const& collisions,
                                          CandType const& candidates,
                                          BCsType const& bcs,
                                          aod::FT0s const& ft0s,
                                          aod::FV0As const& fv0as,
                                          aod::FDDs const& fdds,
                                          TracksWPid const& tracks)
  {
    for (const auto& collision : collisions) {
      float centrality{-1.f};
      const auto rejectionMask = hfEvSel.getHfCollisionRejectionMaskWithUpc<true, CentralityEstimator::None, BCsType>(collision, centrality, ccdb, registry, bcs);
      if (rejectionMask != 0) {
        continue;
      }
      const auto& bc = collision.template bc_as<BCsType>();

      // Determine gap type using SGSelector with BC range checking
      const auto gapResult = hf_upc::determineGapType(collision, bcs, upcThresholds);
      const int gap = gapResult.value;
      const auto numPvContributors = collision.numContrib();

      // Use the BC with FIT activity if available from SGSelector
      auto bcForUPC = bc;
      if (gapResult.bc) {
        bcForUPC = *(gapResult.bc);
      }
      // Get FIT information from the UPC BC
      upchelpers::FITInfo fitInfo{};
      udhelpers::getFITinfo(fitInfo, bcForUPC, bcs, ft0s, fv0as, fdds);

      // Get ZDC energies if available (extract once and reuse)
      const bool hasZdc = bcForUPC.has_zdc();
      float zdcEnergyZNA = -1.f;
      float zdcEnergyZNC = -1.f;
      float zdcTimeZNA = -999.f;
      float zdcTimeZNC = -999.f;

      if (hasZdc) {
        const auto& zdc = bcForUPC.zdc();
        zdcEnergyZNA = zdc.energyCommonZNA();
        zdcEnergyZNC = zdc.energyCommonZNC();
        zdcTimeZNA = zdc.timeZNA();
        zdcTimeZNC = zdc.timeZNC();
        registry.fill(HIST("Data/zdc/energyZNA_vs_energyZNC"), zdcEnergyZNA, zdcEnergyZNC);
        registry.fill(HIST("Data/zdc/timeZNA_vs_timeZNC"), zdcTimeZNA, zdcTimeZNC);
      }
      registry.fill(HIST("Data/fitInfo/ampFT0A_vs_ampFT0C"), fitInfo.ampFT0A, fitInfo.ampFT0C);
      registry.fill(HIST("Data/hUpcGapAfterSelection"), gap);
      registry.fill(HIST("QAevents/hPVcontrVsGap"), gap, collision.numContrib());

      if (gap == 0) {
        registry.fill(HIST("QAevents/ampFT0AVsC_GapA"), fitInfo.ampFT0A, fitInfo.ampFT0C);
        registry.fill(HIST("QAevents/energyZNAvsC_GapA"), zdcEnergyZNA, zdcEnergyZNC);
        registry.fill(HIST("QAevents/timeZNAvsC_GapA"), zdcTimeZNA, zdcTimeZNC);
      }

      if (gap == 1) {
        registry.fill(HIST("QAevents/ampFT0AVsC_GapC"), fitInfo.ampFT0A, fitInfo.ampFT0C);
        registry.fill(HIST("QAevents/energyZNAvsC_GapC"), zdcEnergyZNA, zdcEnergyZNC);
        registry.fill(HIST("QAevents/timeZNAvsC_GapC"), zdcTimeZNA, zdcTimeZNC);
      }

      const auto thisCollId = collision.globalIndex();
      const auto& groupedD0Candidates = candidates.sliceBy(candD0PerCollision, thisCollId);

      // Calculate occupancy and interaction rate if needed
      float occ{-1.f};
      float ir{-1.f};
      if (storeOccupancyAndIR && occEstimator != OccupancyEstimator::None) {
        occ = o2::hf_occupancy::getOccupancyColl(collision, occEstimator);
        ir = mRateFetcher.fetch(ccdb.service, bc.timestamp(), bc.runNumber(), irSource, true) * 1.e-3; // kHz
      }

      auto tracksample = tracks.sliceBy(perCol, collision.globalIndex());
      if (collision.numContrib() > 1) {
        for (const auto& track : tracksample) {
          if (!track.isGlobalTrack()) {
            continue;
          }
          registry.fill(HIST("QAtracks/hEtaTrackVsGap"), gap, track.eta());
          registry.fill(HIST("QAtracks/hPtTrackVsGap"), gap, track.pt());

          if (gap == 0) { // QA for Gap A
            registry.fill(HIST("QAtracks/hTPCnSigmaPi_GapA"), track.p(), track.tpcNSigmaPi());
            registry.fill(HIST("QAtracks/hTPCnSigmaKa_GapA"), track.p(), track.tpcNSigmaKa());
            registry.fill(HIST("QAtracks/hTPCnSigmaPr_GapA"), track.p(), track.tpcNSigmaPr());
            registry.fill(HIST("QAtracks/hTOFnSigmaPi_GapA"), track.p(), track.tofNSigmaPi());
            registry.fill(HIST("QAtracks/hTOFnSigmaKa_GapA"), track.p(), track.tofNSigmaKa());
            registry.fill(HIST("QAtracks/hTOFnSigmaPr_GapA"), track.p(), track.tofNSigmaPr());
            registry.fill(HIST("QAtracks/hTPCTOFnSigmaPi_GapA"), track.p(), track.tpcTofNSigmaPi());
            registry.fill(HIST("QAtracks/hTPCTOFnSigmaKa_GapA"), track.p(), track.tpcTofNSigmaKa());
            registry.fill(HIST("QAtracks/hTPCTOFnSigmaPr_GapA"), track.p(), track.tpcTofNSigmaPr());
            registry.fill(HIST("QAtracks/hTPCNCls_GapA"), track.tpcNClsFound());
            registry.fill(HIST("QAtracks/hTPCChi2_GapA"), track.tpcChi2NCl());
            registry.fill(HIST("QAtracks/hITSNCls_GapA"), track.itsNCls());
            registry.fill(HIST("QAtracks/hDCAxy_GapA"), track.dcaXY());
            registry.fill(HIST("QAtracks/hDCAz_GapA"), track.dcaZ());
          }
          if (gap == 1) { // QA for Gap C
            registry.fill(HIST("QAtracks/hTPCnSigmaPi_GapC"), track.p(), track.tpcNSigmaPi());
            registry.fill(HIST("QAtracks/hTPCnSigmaKa_GapC"), track.p(), track.tpcNSigmaKa());
            registry.fill(HIST("QAtracks/hTPCnSigmaPr_GapC"), track.p(), track.tpcNSigmaPr());
            registry.fill(HIST("QAtracks/hTOFnSigmaPi_GapC"), track.p(), track.tofNSigmaPi());
            registry.fill(HIST("QAtracks/hTOFnSigmaKa_GapC"), track.p(), track.tofNSigmaKa());
            registry.fill(HIST("QAtracks/hTOFnSigmaPr_GapC"), track.p(), track.tofNSigmaPr());
            registry.fill(HIST("QAtracks/hTPCTOFnSigmaPi_GapC"), track.p(), track.tpcTofNSigmaPi());
            registry.fill(HIST("QAtracks/hTPCTOFnSigmaKa_GapC"), track.p(), track.tpcTofNSigmaKa());
            registry.fill(HIST("QAtracks/hTPCTOFnSigmaPr_GapC"), track.p(), track.tpcTofNSigmaPr());
            registry.fill(HIST("QAtracks/hTPCNCls_GapC"), track.tpcNClsFound());
            registry.fill(HIST("QAtracks/hTPCChi2_GapC"), track.tpcChi2NCl());
            registry.fill(HIST("QAtracks/hITSNCls_GapC"), track.itsNCls());
            registry.fill(HIST("QAtracks/hDCAxy_GapC"), track.dcaXY());
            registry.fill(HIST("QAtracks/hDCAz_GapC"), track.dcaZ());
          }
        }
      }

      for (const auto& candidate : groupedD0Candidates) {
        if (yCandRecoMax >= 0. && std::abs(HfHelper::yD0(candidate)) > yCandRecoMax) {
          continue;
        }

        const float massD0 = HfHelper::invMassD0ToPiK(candidate);
        const float massD0bar = HfHelper::invMassD0barToKPi(candidate);
        const auto ptCandidate = candidate.pt();

        auto track0 = candidate.template prong0_as<TracksWPid>();
        auto track1 = candidate.template prong1_as<TracksWPid>();

        registry.fill(HIST("Data/hGapVsEtaTrack0"), gap, track0.eta());
        registry.fill(HIST("Data/hGapVsEtaTrack1"), gap, track1.eta());
        registry.fill(HIST("Data/hGapVsRap"), gap, HfHelper::yD0(candidate));

        if (gap == 0 && candidate.isSelD0() >= selectionFlagD0) { // A side // D0 --> K-Pi+
          registry.fill(HIST("Data/hTPCnSigProng0Pion_GapA"), track0.p(), track0.tpcNSigmaPi());
          registry.fill(HIST("Data/hTPCnSigProng1Kaon_GapA"), track1.p(), track1.tpcNSigmaKa());
          registry.fill(HIST("Data/hTOFnSigProng0Pion_GapA"), track0.p(), track0.tofNSigmaPi());
          registry.fill(HIST("Data/hTOFnSigProng1Kaon_GapA"), track1.p(), track1.tofNSigmaKa());
          registry.fill(HIST("Data/hTpcTofnSigProng0Pion_GapA"), track0.p(), track0.tpcTofNSigmaPi());
          registry.fill(HIST("Data/hTpcTofnSigProng1Kaon_GapA"), track1.p(), track1.tpcTofNSigmaKa());
        }

        if (gap == 0 && candidate.isSelD0bar() >= selectionFlagD0) { // A side // D0-bar --> K+Pi-
          registry.fill(HIST("Data/hTPCnSigProng0Kaon_GapA"), track0.p(), track0.tpcNSigmaKa());
          registry.fill(HIST("Data/hTPCnSigProng1Pion_GapA"), track1.p(), track1.tpcNSigmaPi());
          registry.fill(HIST("Data/hTOFnSigProng0Kaon_GapA"), track0.p(), track0.tofNSigmaKa());
          registry.fill(HIST("Data/hTOFnSigProng1Pion_GapA"), track1.p(), track1.tofNSigmaPi());
          registry.fill(HIST("Data/hTpcTofnSigProng0Kaon_GapA"), track0.p(), track0.tpcTofNSigmaKa());
          registry.fill(HIST("Data/hTpcTofnSigProng1Pion_GapA"), track1.p(), track1.tpcTofNSigmaPi());
        }

        if (gap == 1 && candidate.isSelD0() >= selectionFlagD0) { // C side // D0 --> K-Pi+
          registry.fill(HIST("Data/hTPCnSigProng0Pion_GapC"), track0.p(), track0.tpcNSigmaPi());
          registry.fill(HIST("Data/hTPCnSigProng1Kaon_GapC"), track1.p(), track1.tpcNSigmaKa());
          registry.fill(HIST("Data/hTOFnSigProng0Pion_GapC"), track0.p(), track0.tofNSigmaPi());
          registry.fill(HIST("Data/hTOFnSigProng1Kaon_GapC"), track1.p(), track1.tofNSigmaKa());
          registry.fill(HIST("Data/hTpcTofnSigProng0Pion_GapC"), track0.p(), track0.tpcTofNSigmaPi());
          registry.fill(HIST("Data/hTpcTofnSigProng1Kaon_GapC"), track1.p(), track1.tpcTofNSigmaKa());
        }

        if (gap == 1 && candidate.isSelD0bar() >= selectionFlagD0) { // C side // D0-bar --> K+Pi-
          registry.fill(HIST("Data/hTPCnSigProng0Kaon_GapC"), track0.p(), track0.tpcNSigmaKa());
          registry.fill(HIST("Data/hTPCnSigProng1Pion_GapC"), track1.p(), track1.tpcNSigmaPi());
          registry.fill(HIST("Data/hTOFnSigProng0Kaon_GapC"), track0.p(), track0.tofNSigmaKa());
          registry.fill(HIST("Data/hTOFnSigProng1Pion_GapC"), track1.p(), track1.tofNSigmaPi());
          registry.fill(HIST("Data/hTpcTofnSigProng0Kaon_GapC"), track0.p(), track0.tpcTofNSigmaKa());
          registry.fill(HIST("Data/hTpcTofnSigProng1Pion_GapC"), track1.p(), track1.tpcTofNSigmaPi());
        }

        if (candidate.isSelD0() >= selectionFlagD0) {
          registry.fill(HIST("hMass"), massD0, ptCandidate);
          registry.fill(HIST("hMassFinerBinning"), massD0, ptCandidate);
          registry.fill(HIST("hMassVsPhi"), massD0, ptCandidate, candidate.phi());
        }
        if (candidate.isSelD0bar() >= selectionFlagD0bar) {
          registry.fill(HIST("hMass"), massD0bar, ptCandidate);
          registry.fill(HIST("hMassFinerBinning"), massD0bar, ptCandidate);
          registry.fill(HIST("hMassVsPhi"), massD0bar, ptCandidate, candidate.phi());
        }

        // Fill THnSparse with structure matching histogram axes: [mass, pt, (mlScores if FillMl), rapidity, d0Type, (cent if storeCentrality), (occ, ir if storeOccupancyAndIR), gapType, FT0A, FT0C, FV0A, FDDA, FDDC, ZNA, ZNC]
        auto fillTHnData = [&](float mass, int d0Type) {
          // Pre-calculate vector size to avoid reallocations
          constexpr int NAxesBase = 11;                       // mass, pt, rapidity, d0Type, gapType, FT0A, FT0C, FV0A, FDDA, FDDC, ZNA, ZNC, nPVcontr
          constexpr int NAxesMl = FillMl ? 3 : 0;             // 3 ML scores if FillMl
          int const nAxesCent = storeCentrality ? 1 : 0;      // centrality if storeCentrality
          int const nAxesOccIR = storeOccupancyAndIR ? 2 : 0; // occupancy and IR if storeOccupancyAndIR
          int const nAxesZdcEnergy = storeZdcEnergy ? 2 : 0;  // ZDC energy if storeZdcEnergy
          int const nAxesZdcTime = storeZdcTime ? 2 : 0;      // ZDC time if storeZdctime
          int const nAxesEtaProngs = storeEtaProngs ? 2 : 0;  // Eta distributions of prong
          int const nAxesTotal = NAxesBase + NAxesMl + nAxesCent + nAxesOccIR + nAxesZdcEnergy + nAxesZdcTime + nAxesEtaProngs;

          std::vector<double> valuesToFill;
          valuesToFill.reserve(nAxesTotal);

          // Fill values in order matching histogram axes
          valuesToFill.push_back(static_cast<double>(mass));
          valuesToFill.push_back(static_cast<double>(ptCandidate));
          if constexpr (FillMl) {
            auto const& mlScores = candidate.mlProbD0();
            if (mlScores.size() == NAxesMl) {
              valuesToFill.push_back(mlScores[0]);
              valuesToFill.push_back(mlScores[1]);
              valuesToFill.push_back(mlScores[2]);
            }
          }
          valuesToFill.push_back(static_cast<double>(HfHelper::yD0(candidate)));
          valuesToFill.push_back(static_cast<double>(d0Type));
          if (storeCentrality) {
            valuesToFill.push_back(centrality);
          }
          if (storeOccupancyAndIR) {
            valuesToFill.push_back(occ);
            valuesToFill.push_back(ir);
          }
          valuesToFill.push_back(static_cast<double>(gap));
          valuesToFill.push_back(static_cast<double>(fitInfo.ampFT0A));
          valuesToFill.push_back(static_cast<double>(fitInfo.ampFT0C));
          valuesToFill.push_back(static_cast<double>(fitInfo.ampFV0A));
          valuesToFill.push_back(static_cast<double>(fitInfo.ampFDDA));
          valuesToFill.push_back(static_cast<double>(fitInfo.ampFDDC));
          valuesToFill.push_back(static_cast<double>(numPvContributors));
          if (storeZdcEnergy) {
            valuesToFill.push_back(static_cast<double>(zdcEnergyZNA));
            valuesToFill.push_back(static_cast<double>(zdcEnergyZNC));
          }
          if (storeZdcTime) {
            valuesToFill.push_back(static_cast<double>(zdcTimeZNA));
            valuesToFill.push_back(static_cast<double>(zdcTimeZNC));
          }
          if (storeEtaProngs) {
            valuesToFill.push_back(static_cast<double>(track0.eta()));
            valuesToFill.push_back(static_cast<double>(track1.eta()));
          }
          if constexpr (FillMl) {
            registry.get<THnSparse>(HIST("hBdtScoreVsMassVsPtVsPtBVsYVsOriginVsD0Type"))->Fill(valuesToFill.data());
          } else {
            registry.get<THnSparse>(HIST("hMassVsPtVsPtBVsYVsOriginVsD0Type"))->Fill(valuesToFill.data());
          }
        };

        if (candidate.isSelD0() >= selectionFlagD0) {
          fillTHnData(massD0, SigD0);
          fillTHnData(massD0, candidate.isSelD0bar() ? ReflectedD0 : PureSigD0);
        }
        if (candidate.isSelD0bar() >= selectionFlagD0bar) {
          fillTHnData(massD0bar, SigD0bar);
          fillTHnData(massD0bar, candidate.isSelD0() ? ReflectedD0bar : PureSigD0bar);
        }
      }
    }
  }

  // DCAFitterN, without centrality.
  void processDataWithDCAFitterN(D0Candidates const&, DstarCandidates const& dstarCandidates, Collisions const& collisions, aod::TracksWExtra const& tracks, aod::BcFullInfos const& bcs)
  {
    processData<aod::hf_cand::VertexerType::DCAFitter, false>(selectedD0Candidates, dstarCandidates, collisions, tracks, bcs);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processDataWithDCAFitterN, "Process reconstructed D0-D* pairs with DCAFitterN", true);

  // DCAFitterN, with centrality tables.
  void processDataWithDCAFitterNCent(D0Candidates const&, DstarCandidates const& dstarCandidates, CollisionsCent const& collisions, aod::TracksWExtra const& tracks, aod::BcFullInfos const& bcs)
  {
    processData<aod::hf_cand::VertexerType::DCAFitter, false>(selectedD0Candidates, dstarCandidates, collisions, tracks, bcs);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processDataWithDCAFitterNCent, "Process reconstructed D0-D* pairs with DCAFitterN and centrality", false);

  // KFParticle D0 reconstruction, without centrality.
  void processDataWithKFParticle(D0CandidatesKF const&, DstarCandidates const& dstarCandidates, Collisions const& collisions, aod::TracksWExtra const& tracks, aod::BcFullInfos const& bcs)
  {
    processData<aod::hf_cand::VertexerType::KfParticle, false>(selectedD0CandidatesKF, dstarCandidates, collisions, tracks, bcs);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processDataWithKFParticle, "Process reconstructed D0-D* pairs with KFParticle D0 reconstruction", false);

  // DCAFitterN with D0 ML information, without centrality.
  void processDataWithDCAFitterNMl(D0CandidatesMl const&, DstarCandidates const& dstarCandidates, Collisions const& collisions, aod::TracksWExtra const& tracks, aod::BcFullInfos const& bcs)
  {
    processData<aod::hf_cand::VertexerType::DCAFitter, true>(selectedD0CandidatesMl, dstarCandidates, collisions, tracks, bcs);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processDataWithDCAFitterNMl, "Process reconstructed D0-D* pairs with DCAFitterN and D0 ML information", false);

  // DCAFitterN with D0 ML information and centrality.
  void processDataWithDCAFitterNMlCent(D0CandidatesMl const&, DstarCandidates const& dstarCandidates, CollisionsCent const& collisions, aod::TracksWExtra const& tracks, aod::BcFullInfos const& bcs)
  {
    processData<aod::hf_cand::VertexerType::DCAFitter, true>(selectedD0CandidatesMl, dstarCandidates, collisions, tracks, bcs);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processDataWithDCAFitterNMlCent, "Process reconstructed D0-D* pairs with DCAFitterN, D0 ML information and centrality", false);

  // KFParticle D0 reconstruction with D0 ML information.
  void processDataWithKFParticleMl(D0CandidatesMlKF const&, DstarCandidates const& dstarCandidates, Collisions const& collisions, aod::TracksWExtra const& tracks, aod::BcFullInfos const& bcs)
  {
    processData<aod::hf_cand::VertexerType::KfParticle, true>(selectedD0CandidatesMlKF, dstarCandidates, collisions, tracks, bcs);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processDataWithKFParticleMl, "Process reconstructed D0-D* pairs with KFParticle D0 reconstruction and D0 ML information", false);
  // TODO: add processKFParticleMlCent

  
  //New ProcessMC function for Tcc
  template <int ReconstructionType, bool ApplyML, typename D0CandType, typename DstarCandType, typename CollType, typename BCsType>
  void processMc(D0CandType const& d0Candidates,
                 DstarCandType const& dstarCandidates,
                 aod::McParticles const& mcParticles,
                 TracksSelQuality const& tracks,
                 CollType const& collisions,
                 McCollisionsWithCentrality const& mcCollisions,
                 BCsType const& bcs,
                 aod::Hf2Prongs const& skimD0s,
                 aod::HfDstars const& skimDstars)
  {
    //Count number of collisions
    registry.fill(HIST("hCollisionsMcReco"), 0., static_cast<double>(collisions.size()));
    registry.fill(HIST("hCollisionsMcGen"), 0., static_cast<double>(mcCollisions.size()));

    //Get the desired decay channels of D0 - > K pi and Dstar - > D0 pi -> pi K pi
    constexpr int channelD0 = static_cast<int>(o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiK);
    constexpr int channelDstar = static_cast<int>(o2::hf_decay::hf_cand_dstar::DecayChannelMain::DstarToPiKPi);

    //Stuff for finding where we lose generated D0 D* pairs
    struct RecoTraceCandidate {
      int64_t collisionId;
      bool selected;
      bool matched;
      ROOT::Math::PxPyPzMVector p4;
    };
    struct RecoTraceMeson {
      int sign;
      bool skimmed = false;
      std::vector<RecoTraceCandidate> candidates{};
    };
    using D0DaughterKey = std::array<int, 2>;
    using DstarDaughterKey = std::array<int, 3>;

    struct GenPairTrace {
      D0DaughterKey d0Key;
      DstarDaughterKey dstarKey;
      double genPt;
    };

    std::map<D0DaughterKey, RecoTraceMeson> traceD0;
    std::map<DstarDaughterKey, RecoTraceMeson> traceDstar;
    std::vector<GenPairTrace> tracePairs;
    std::unordered_set<int> wantedDaughters;

    const auto daughterKey = [](int first, int second) -> D0DaughterKey {
      return {std::min(first, second), std::max(first, second)};
    };

    //For cut analysis of independant D0
    for (const auto& d0 : d0Candidates) {
      if (!(d0.hfflag() & (1 << aod::hf_cand_2prong::DecayType::D0ToPiK))) {
        continue;
      }

      //get D0 observables
      const double ptD0 = d0.pt();
      const double dcaD0 = std::abs(d0.impactParameterXY());
      const double normDauIPXY = std::min(std::abs(d0.impactParameterNormalised0()), std::abs(d0.impactParameterNormalised1()));

      //Check if particle is D0 or background
      const int matchFlag = static_cast<int>(d0.flagMcMatchRec());
      const bool matchedD0Candidate = std::abs(matchFlag) == channelD0;

      // These eight quantities have one value per candidate.
      if (matchedD0Candidate) {
        registry.fill(HIST("QA/D0/Sig/DCA"), dcaD0, ptD0);
        registry.fill(HIST("QA/D0/Sig/d0d0"), d0.impactParameterProduct(), ptD0);
        registry.fill(HIST("QA/D0/Sig/cpa"), d0.cpa(), ptD0);
        registry.fill(HIST("QA/D0/Sig/cpaXY"), d0.cpaXY(), ptD0);
        registry.fill(HIST("QA/D0/Sig/normDecLenXY"), d0.decayLengthXYNormalised(), ptD0);
        registry.fill(HIST("QA/D0/Sig/decLen"), d0.decayLength(), ptD0);
        registry.fill(HIST("QA/D0/Sig/decLenXY"), d0.decayLengthXY(), ptD0);
        registry.fill(HIST("QA/D0/Sig/normDauIPXY"), normDauIPXY, ptD0);
      } else {
        registry.fill(HIST("QA/D0/Bkg/DCA"), dcaD0, ptD0);
        registry.fill(HIST("QA/D0/Bkg/d0d0"), d0.impactParameterProduct(), ptD0);
        registry.fill(HIST("QA/D0/Bkg/cpa"), d0.cpa(), ptD0);
        registry.fill(HIST("QA/D0/Bkg/cpaXY"), d0.cpaXY(), ptD0);
        registry.fill(HIST("QA/D0/Bkg/normDecLenXY"), d0.decayLengthXYNormalised(), ptD0);
        registry.fill(HIST("QA/D0/Bkg/decLen"), d0.decayLength(), ptD0);
        registry.fill(HIST("QA/D0/Bkg/decLenXY"), d0.decayLengthXY(), ptD0);
        registry.fill(HIST("QA/D0/Bkg/normDauIPXY"), normDauIPXY, ptD0);
      }

      //Positive and negative D0 daughters
      const auto pos = d0.template prong0_as<TracksSelQuality>();
      const auto neg = d0.template prong1_as<TracksSelQuality>();

      // These six quantities depend on which daughter is assigned the kaon mass.
      for (const int sign : {1, -1}) {
        const bool isD0 = sign > 0;
        const bool matchedHypothesis = matchFlag == sign * channelD0;

        const auto& pion = isD0 ? pos : neg;
        const auto& kaon = isD0 ? neg : pos;

        //get particle mass
        double mass;
        if constexpr (ReconstructionType == aod::hf_cand::VertexerType::KfParticle) {
          mass = isD0 ? d0.kfGeoMassD0() : d0.kfGeoMassD0bar();
        } else {
          mass = isD0 ? HfHelper::invMassD0ToPiK(d0) : HfHelper::invMassD0barToKPi(d0);
        }

        //Check if D0 passes selection
        const bool passesD0Selection = isD0 ? d0.isSelD0() >= selectionFlagD0 : d0.isSelD0bar() >= selectionFlagD0bar;

        //If D0 passes selection, plot its mass
        if (passesD0Selection) {
          registry.fill(HIST("hMassD0RecoSelected"), mass);
        }

        //If agreed with correct charge hypothesis, get pT before and after selection
        if (matchedHypothesis) {
          registry.fill(HIST("QA/D0/Sig/ptD0"), ptD0);
          if (passesD0Selection) {
            registry.fill(HIST("QA/D0/Sig/ptD0Selected"), ptD0);
          }
        }

        //Values that are plotted
        const double massDifference = std::abs(mass - o2::constants::physics::MassD0);
        const double absCosThetaStar = std::abs(isD0 ? HfHelper::cosThetaStarD0(d0) : HfHelper::cosThetaStarD0bar(d0));

        //Plots D0 QA histograms
        if (matchedHypothesis) {
          registry.fill(HIST("QA/D0/Sig/m"), massDifference, ptD0);
          registry.fill(HIST("QA/D0/Sig/cosThetaStar"), absCosThetaStar, ptD0);
          registry.fill(HIST("QA/D0/Sig/ptK"), kaon.pt(), ptD0);
          registry.fill(HIST("QA/D0/Sig/ptPi"), pion.pt(), ptD0);
          registry.fill(HIST("QA/D0/Sig/d0K"), std::abs(kaon.dcaXY()), ptD0);
          registry.fill(HIST("QA/D0/Sig/d0pi"), std::abs(pion.dcaXY()), ptD0);
        } else {
          registry.fill(HIST("QA/D0/Bkg/m"), massDifference, ptD0);
          registry.fill(HIST("QA/D0/Bkg/cosThetaStar"), absCosThetaStar, ptD0);
          registry.fill(HIST("QA/D0/Bkg/ptK"), kaon.pt(), ptD0);
          registry.fill(HIST("QA/D0/Bkg/ptPi"), pion.pt(), ptD0);
          registry.fill(HIST("QA/D0/Bkg/d0K"), std::abs(kaon.dcaXY()), ptD0);
          registry.fill(HIST("QA/D0/Bkg/d0pi"), std::abs(pion.dcaXY()), ptD0);
        }
      }
    }//End cut analysis

    //Reconstructed Level
    for (const auto& dstar : dstarCandidates) {
      //Stage 1: all incoming Dstar candidates
      registry.fill(HIST("hTccPairFlowMc"), 1.);

      //Cut analysis for Dstar and it's daughter D0
      if (dstar.isRecoD0Flag() && dstar.signSoftPi() != 0) {
        //Plotted variables for Dstar
        const int qaDstarSign = dstar.signSoftPi() > 0 ? 1 : -1;
        const bool qaMatchedDstar = static_cast<int>(dstar.flagMcMatchRec()) == qaDstarSign * channelDstar;

        const double qaPtDstar = dstar.pt();
        const double qaMassDstar = qaDstarSign > 0 ? dstar.invMassDstar() : dstar.invMassAntiDstar();
        const double qaMassD0 = qaDstarSign > 0 ? dstar.invMassD0() : dstar.invMassD0Bar();
        const double qaDeltaM = std::abs(qaMassDstar - qaMassD0);

        //Plotted variables for D0 from Dstar
        const double qaPtD0 = dstar.ptD0();
        const bool qaDstarPlus = qaDstarSign > 0;
        const auto qaProng0 = dstar.template prong0_as<TracksSelQuality>();
        const auto qaProng1 = dstar.template prong1_as<TracksSelQuality>();

        const double qaD0MassDiff = std::abs(qaMassD0 - o2::constants::physics::MassD0);
        const double qaD0AbsCosTheta = std::abs(qaDstarPlus ? dstar.cosThetaStarD0() : dstar.cosThetaStarD0Bar());
        const double qaKaonPt = qaDstarPlus ? qaProng1.pt() : qaProng0.pt();
        const double qaPionPt = qaDstarPlus ? qaProng0.pt() : qaProng1.pt();
        const double qaKaonDca = std::abs(qaDstarPlus ? dstar.impactParameter1() : dstar.impactParameter0());
        const double qaPionDca = std::abs(qaDstarPlus ? dstar.impactParameter0() : dstar.impactParameter1());
        const double qaD0NormDauIPXY = std::min(std::abs(dstar.impactParameterNormalised0()), std::abs(dstar.impactParameterNormalised1()));

        if (qaMatchedDstar) {
          registry.fill(HIST("QA/Dstar/Sig/ptDstar"), qaPtDstar);
          registry.fill(HIST("QA/Dstar/Sig/deltaM"), qaDeltaM, qaPtDstar);
          registry.fill(HIST("QA/Dstar/Sig/ptSoftPi"), dstar.ptSoftPi(), qaPtDstar);
          registry.fill(HIST("QA/Dstar/Sig/d0SoftPi"), std::abs(dstar.impParamSoftPi()), qaPtDstar);
          registry.fill(HIST("QA/Dstar/Sig/d0SoftPiNormalised"), std::abs(dstar.normalisedImpParamSoftPi()), qaPtDstar);

          registry.fill(HIST("QA/D0FromDstar/Sig/m"), qaD0MassDiff, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Sig/DCA"), std::abs(dstar.impactParameterXYD0()), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Sig/cosThetaStar"), qaD0AbsCosTheta, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Sig/ptK"), qaKaonPt, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Sig/ptPi"), qaPionPt, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Sig/d0K"), qaKaonDca, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Sig/d0pi"), qaPionDca, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Sig/d0d0"), dstar.impactParameterProductD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Sig/cpa"), dstar.cpaD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Sig/cpaXY"), dstar.cpaXYD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Sig/normDecLenXY"), dstar.decayLengthXYNormalisedD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Sig/decLen"), dstar.decayLengthD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Sig/decLenXY"), dstar.decayLengthXYD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Sig/normDauIPXY"), qaD0NormDauIPXY, qaPtD0);
        } else {
          registry.fill(HIST("QA/Dstar/Bkg/ptDstar"), qaPtDstar);
          registry.fill(HIST("QA/Dstar/Bkg/deltaM"), qaDeltaM, qaPtDstar);
          registry.fill(HIST("QA/Dstar/Bkg/ptSoftPi"), dstar.ptSoftPi(), qaPtDstar);
          registry.fill(HIST("QA/Dstar/Bkg/d0SoftPi"), std::abs(dstar.impParamSoftPi()), qaPtDstar);
          registry.fill(HIST("QA/Dstar/Bkg/d0SoftPiNormalised"), std::abs(dstar.normalisedImpParamSoftPi()), qaPtDstar);

          registry.fill(HIST("QA/D0FromDstar/Bkg/m"), qaD0MassDiff, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Bkg/DCA"), std::abs(dstar.impactParameterXYD0()), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Bkg/cosThetaStar"), qaD0AbsCosTheta, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Bkg/ptK"), qaKaonPt, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Bkg/ptPi"), qaPionPt, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Bkg/d0K"), qaKaonDca, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Bkg/d0pi"), qaPionDca, qaPtDstar);
          registry.fill(HIST("QA/D0FromDstar/Bkg/d0d0"), dstar.impactParameterProductD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Bkg/cpa"), dstar.cpaD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Bkg/cpaXY"), dstar.cpaXYD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Bkg/normDecLenXY"), dstar.decayLengthXYNormalisedD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Bkg/decLen"), dstar.decayLengthD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Bkg/decLenXY"), dstar.decayLengthXYD0(), qaPtD0);
          registry.fill(HIST("QA/D0FromDstar/Bkg/normDauIPXY"), qaD0NormDauIPXY, qaPtD0);
        }
      }//End cut analysis for Dstar and it's daughter D0

      //Get Dstar charge sign from softPi sign
      const auto softPiSign = dstar.signSoftPi();
      const int expectedDstarSign = softPiSign > 0 ? 1 : -1;
      const bool dstarMatchesPairSign = softPiSign != 0 && static_cast<int>(dstar.flagMcMatchRec()) == expectedDstarSign * channelDstar;

      //Stage 2: Check if Dstar - > D0 pi is satisfied
      if (!dstar.isSelDstarToD0Pi()) {
        continue;
      }
      registry.fill(HIST("hTccPairFlowMc"), 2.);

      if (softPiSign == 0) {
        continue;
      }
      registry.fill(HIST("hTccPairFlowMc"), 3.);

      const double massDstar = expectedDstarSign > 0 ? dstar.invMassDstar() : dstar.invMassAntiDstar();

      //3 momentum D*
      const auto pDstar = dstar.pVector();

      //4 momentum D*
      const ROOT::Math::PxPyPzMVector fourVectorDstar(pDstar[0], pDstar[1], pDstar[2], massDstar);

      //Get D0 candidates in D*'s collision
      const auto d0s = d0Candidates.sliceBy(candD0PerCollision, dstar.collisionId());

      for (const auto& d0 : d0s) {
        registry.fill(HIST("hTccPairFlowMc"), 4.);
        
        //Check if D0 -> K Pi flag is satisfied
        if (!(d0.hfflag() & (1 << aod::hf_cand_2prong::DecayType::D0ToPiK))) {
          continue;
        }
        registry.fill(HIST("hTccPairFlowMc"), 5.);

        const int d0MatchFlagForPair = dstarMatchesPairSign ? static_cast<int>(d0.flagMcMatchRec()) : 0;
        const bool bothConstituentsMatch = std::abs(d0MatchFlagForPair) == channelD0;
        if (bothConstituentsMatch) {
          registry.fill(HIST("hTccPairFlowMcMatched"), 1.);
        }

        const bool passesD0 = d0.isSelD0() >= selectionFlagD0;
        const bool passesD0bar = d0.isSelD0bar() >= selectionFlagD0bar;
        const bool passesEitherD0 = passesD0 || passesD0bar;

        if (passesEitherD0) {
          registry.fill(HIST("hTccPairFlowMc"), 6.);
        } else if (!bothConstituentsMatch) {
          continue;
        }

        // Test track sharing for the matched diagnostics even when the D0 failed selection.
        const bool sharesTracks = d0.prong0Id() == dstar.prong0Id() ||
                                  d0.prong0Id() == dstar.prong1Id() ||
                                  d0.prong0Id() == dstar.prongPiId() ||
                                  d0.prong1Id() == dstar.prong0Id() ||
                                  d0.prong1Id() == dstar.prong1Id() ||
                                  d0.prong1Id() == dstar.prongPiId();
        if (sharesTracks) {
          continue;
        }

        if (bothConstituentsMatch) {
          registry.fill(HIST("hTccPairFlowMcMatched"), 2.);
          if (d0MatchFlagForPair > 0 ? passesD0 : passesD0bar) {
            registry.fill(HIST("hTccPairFlowMcMatched"), 3.);
          }
        }

        if (!passesEitherD0) {
          continue;
        }
        registry.fill(HIST("hTccPairFlowMc"), 7.);

        //Reconstructed constituent masses
        const auto pD0 = d0.pVector();

        for (const int expectedD0Sign : {1, -1}) {
          if ((expectedD0Sign > 0 && !passesD0) || (expectedD0Sign < 0 && !passesD0bar)){
            continue;
          }

          double massD0;

          if constexpr (ReconstructionType == aod::hf_cand::VertexerType::KfParticle) {
            massD0 = expectedD0Sign > 0 ? d0.kfGeoMassD0() : d0.kfGeoMassD0bar();
          } else {
            massD0 = expectedD0Sign > 0 ? HfHelper::invMassD0ToPiK(d0) : HfHelper::invMassD0barToKPi(d0);
          }

          //4 momentum D0
          const ROOT::Math::PxPyPzMVector fourVectorD0(pD0[0], pD0[1], pD0[2], massD0);

          //4 momentum Tetraquark
          const auto fourVectorTcc = fourVectorD0 + fourVectorDstar;

          const double massTcc = fourVectorTcc.M();
          const double ptTcc = fourVectorTcc.Pt();
          const double yTcc = fourVectorTcc.Rapidity();

          if (yTccRecoMax >= 0. && std::abs(yTcc) > yTccRecoMax) {
            continue;
          }
          registry.fill(HIST("hTccPairFlowMc"), 8.);

          if (d0MatchFlagForPair == expectedD0Sign * channelD0) {
            registry.fill(HIST("hTccPairFlowMcMatched"), 4.);
          }

          //Inclusive reconstructed pairs
          registry.fill(HIST("hMassTcc"), massTcc);
          registry.fill(HIST("hMassD0VsMassDstarRecoPairs"), massDstar, massD0);
          registry.fill(HIST("hPtTcc"), ptTcc);
          registry.fill(HIST("hMassVsPtTcc"), massTcc, ptTcc);

          registry.fill(HIST("hMassD0InSelectedRecoPairs"), massD0);
          registry.fill(HIST("hPtD0InSelectedRecoPairs"), d0.pt());
          registry.fill(HIST("hEtaD0InSelectedRecoPairs"), d0.eta());
          registry.fill(HIST("hYD0InSelectedRecoPairs"), fourVectorD0.Rapidity());

          registry.fill(HIST("hMassDstarInSelectedRecoPairs"), massDstar);
          registry.fill(HIST("hPtDstarInSelectedRecoPairs"), dstar.pt());
          registry.fill(HIST("hEtaDstarInSelectedRecoPairs"), dstar.eta());
          registry.fill(HIST("hYDstarInSelectedRecoPairs"), fourVectorDstar.Rapidity());

          if (storeCentrality || storeOccupancyAndIR) {
            const auto collision = collisions.rawIteratorAt(dstar.collisionId() - collisions.offset());

            float cent{-1.f};
            float occ{-1.f};
            float ir{-1.f};
            const auto numPvContributors = collision. numContrib();

            if (storeCentrality && centEstimator != CentralityEstimator::None) {
              cent = getCentralityColl(collision, centEstimator);
            }

            if (storeOccupancyAndIR && occEstimator != OccupancyEstimator::None) {
              occ = getOccupancyColl(collision, occEstimator);
              const auto bc = collision.template bc_as<BCsType>();
              ir = mRateFetcher.fetch(ccdb.service, bc.timestamp(), bc.runNumber(), irSource, true) * 1.e-3; //kHz
            }

            std::array<double, 7> values{massTcc, ptTcc, yTcc};
            std::size_t next = 3;

            if (storeCentrality) {
              values[next++] = cent;
              values[next++] = static_cast<double>(numPvContributors);
            }
            if (storeOccupancyAndIR) {
              values[next++] = occ;
              values[next] = ir;
            }

            registry.get<THnSparse>(HIST("hSparseTccReco"))->Fill(values.data());

          }






          //Reconstructed Level Trurth Matching

          const bool matchedD0 = static_cast<int>(d0.flagMcMatchRec()) == expectedD0Sign * channelD0;
          const bool matchedDstar = static_cast<int>(dstar.flagMcMatchRec()) == expectedDstarSign * channelDstar;
          registry.fill(HIST("hMcPairTruthStatus"), static_cast<int>(matchedD0) + 2 * static_cast<int>(matchedDstar));
           
          if (matchedD0 && matchedDstar) {
            registry.fill(HIST("hPtRecSig"), ptTcc);

            registry.fill(HIST("hMassD0InMatchedRecoPairs"), massD0);
            registry.fill(HIST("hPtD0InMatchedRecoPairs"), d0.pt());
            registry.fill(HIST("hEtaD0InMatchedRecoPairs"), d0.eta());
            registry.fill(HIST("hYD0InMatchedRecoPairs"), fourVectorD0.Rapidity());

            registry.fill(HIST("hMassDstarInMatchedRecoPairs"), massDstar);
            registry.fill(HIST("hPtDstarInMatchedRecoPairs"), dstar.pt());
            registry.fill(HIST("hEtaDstarInMatchedRecoPairs"), dstar.eta());
            registry.fill(HIST("hYDstarInMatchedRecoPairs"), fourVectorDstar.Rapidity());
          }

        } //Close flavour-hypothesis loop
      } //Close D0 candidate Loop
    } //Close Dstar candidate loop

    //Generated level
    //Generated D0 D* pairs without common parent

    struct GenD0DecayInfo {
      bool matched = false;
      std::vector<int> daughterIds;
    };

    std::unordered_map<int64_t, std::vector<int64_t>> genD0IdsByCollision;
    std::unordered_map<int64_t, GenD0DecayInfo> genD0DecayCache;

    for (const auto& genD0 : mcParticles) {
      if (std::abs(genD0.pdgCode()) != o2::constants::physics::Pdg::kD0) {
        continue;
      }
      if (genD0.mcCollisionId() < 0) {
        continue;
      }

      // Keep every D0 here so the existing generated pair cut-flow keeps its denominator.
      genD0IdsByCollision[genD0.mcCollisionId()].push_back(genD0.globalIndex());

      auto& decayInfo = genD0DecayCache[genD0.globalIndex()];
      decayInfo.matched = RecoDecay::isMatchedMCGen(
        mcParticles, genD0, o2::constants::physics::Pdg::kD0,
        std::array<int, 2>{+kPiPlus, -kKPlus},
        true, nullptr, 1, &decayInfo.daughterIds);

      if (!decayInfo.matched) {
        continue;
      }

      const double eta = genD0.eta();
      if (!std::isfinite(eta) || (etaGenMesonMax >= 0. && std::abs(eta) >= etaGenMesonMax)) {
        continue;
      }

      const ROOT::Math::PxPyPzEVector p4D0(genD0.px(), genD0.py(), genD0.pz(), genD0.e());
      registry.fill(HIST("hMassD0GenSelected"), p4D0.M());
    }

    for (const auto& genDstar : mcParticles) {
      if (std::abs(genDstar.pdgCode()) != o2::constants::physics::Pdg::kDStar) {
        continue;
      }

      const auto collisionIt = genD0IdsByCollision.find(genDstar.mcCollisionId());

      if (collisionIt == genD0IdsByCollision.end()) {
        continue;
      }

      //Check Dstar -> D0 pi and get its daugthers
      std::vector<int> dstarDaughterIds;

      const bool matchesDstarDecay = RecoDecay::isMatchedMCGen(mcParticles, genDstar, o2::constants::physics::Pdg::kDStar,
                    std::array<int, 2>{o2::constants::physics::Pdg::kD0, +kPiPlus}, true, nullptr, 1, &dstarDaughterIds);

      int internalD0Id = -1;
      int softPiId = -1;

      if (matchesDstarDecay) {
        for (const int daughterId : dstarDaughterIds) {
          const auto daughter = mcParticles.rawIteratorAt(daughterId - mcParticles.offset());

          if (std::abs(daughter.pdgCode()) == o2::constants::physics::Pdg::kD0) {
            internalD0Id = daughterId;
          } else if (std::abs(daughter.pdgCode()) == kPiPlus) {
            softPiId = daughterId;
          }
        }
      }

      //Check the Dstar's internal D0 -> pi K decay
      std::vector<int> internalD0DaughterIds;
      bool matchesInternalD0Decay = false;

      if (matchesDstarDecay && internalD0Id >= 0 && softPiId >= 0) {
        const auto internalD0 = mcParticles.rawIteratorAt(internalD0Id - mcParticles.offset());

        matchesInternalD0Decay = RecoDecay::isMatchedMCGen(mcParticles, internalD0, o2::constants::physics::Pdg::kD0,
                                    std::array<int, 2>{+kPiPlus, -kKPlus}, true, nullptr, 1, &internalD0DaughterIds);
      }

      //Construct Dstar 4-momentum once outside loop to save computing time
      const ROOT::Math::PxPyPzEVector fourVectorGenDstar(genDstar.px(), genDstar.py(), genDstar.pz(), genDstar.e());

      const double etaGenDstar = genDstar.eta();
      const bool passesDstarEta = std::isfinite(etaGenDstar) && (etaGenMesonMax < 0. || std::abs(etaGenDstar) < etaGenMesonMax);

      if (matchesDstarDecay && matchesInternalD0Decay && passesDstarEta) {
        registry.fill(HIST("hMassDstarGenSelected"), fourVectorGenDstar.M());
      }

      //Pair with every generated D0 in the same MC collision
      for (const int64_t genD0Id : collisionIt->second) {
        const auto genD0 = mcParticles.rawIteratorAt(genD0Id - mcParticles.offset());

        //Stage 1: same collision mesons
        registry.fill(HIST("hTccPairFlowGen"), 1.);

        //Stage 2: exclude Dstar's own direct D0 daugther
        bool isDstarDaughter = false;

        for (const auto motherId : genD0.mothersIds()) {
          if (motherId == genDstar.globalIndex()) {
            isDstarDaughter = true;
            break;
          }
        }

        if (isDstarDaughter) {
          continue;
        }

        registry.fill(HIST("hTccPairFlowGen"), 2.);

        //Stage 3: require full decay chain
        if (!matchesDstarDecay || !matchesInternalD0Decay) {
          continue;
        }

        const auto& decayInfo = genD0DecayCache.at(genD0.globalIndex());

        if (!decayInfo.matched) {
          continue;
        }

        const auto& independentD0DaughterIds = decayInfo.daughterIds;

        registry.fill(HIST("hTccPairFlowGen"), 3.);

        //Stage 4: check no shared-track selection
        std::array<int, 5> finalDaughterIds{
          independentD0DaughterIds[0],
          independentD0DaughterIds[1],
          internalD0DaughterIds[0],
          internalD0DaughterIds[1],
          softPiId};

        std::sort(finalDaughterIds.begin(), finalDaughterIds.end());

        if (std::adjacent_find(finalDaughterIds.begin(), finalDaughterIds.end()) != finalDaughterIds.end()) {
          continue;
        }

        registry.fill(HIST("hTccPairFlowGen"), 4.);

        //construct the pair from generated momenta and energies
        const ROOT::Math::PxPyPzEVector fourVectorGenD0(
          genD0.px(), genD0.py(), genD0.pz(), genD0.e());

        const auto fourVectorGenPair = fourVectorGenD0 + fourVectorGenDstar;

        //Stage 5: generated pair rapidity selection
        if (yTccGenMax >= 0. && std::abs(fourVectorGenPair.Rapidity()) > yTccGenMax) {
          continue;
        }

        registry.fill(HIST("hTccPairFlowGen"), 5.);

        // Stage 6: both generated mesons inside the eta acceptance.
        const double etaD0 = genD0.eta();
        const double etaDstar = genDstar.eta();

        if (!std::isfinite(etaD0) || !std::isfinite(etaDstar)) {
          continue;
        }

        if (etaGenMesonMax >= 0. && (std::abs(etaD0) >= etaGenMesonMax || std::abs(etaDstar) >= etaGenMesonMax)) {
          continue;
        }

        registry.fill(HIST("hTccPairFlowGen"), 6.);

        //Stage 7: All tracks within |Eta| < 0.9 limit

        const bool allDaughtersInEta = std::all_of(
          finalDaughterIds.begin(), finalDaughterIds.end(),
          [&mcParticles](int daughterId) {
            const auto daughter = mcParticles.rawIteratorAt(daughterId - mcParticles.offset());
            const double eta = daughter.eta();
            return std::isfinite(eta) && std::abs(eta) < 0.9;
          });

        if (allDaughtersInEta) {
          registry.fill(HIST("hTccPairFlowGen"), 7.);
          const auto d0Key = daughterKey(independentD0DaughterIds[0], independentD0DaughterIds[1]);
          const auto internalKey = daughterKey(internalD0DaughterIds[0], internalD0DaughterIds[1]);
          const DstarDaughterKey dstarKey{internalKey[0], internalKey[1], softPiId};

          traceD0.try_emplace(d0Key, RecoTraceMeson{genD0.pdgCode() > 0 ? 1 : -1});
          traceDstar.try_emplace(dstarKey, RecoTraceMeson{genDstar.pdgCode() > 0 ? 1 : -1});
          tracePairs.push_back({d0Key, dstarKey, fourVectorGenPair.Pt()});
          wantedDaughters.insert(finalDaughterIds.begin(), finalDaughterIds.end());
        }

        const double deltaEtaGen = genD0.eta() - genDstar.eta();
        const double deltaPhiGen = RecoDecay::constrainAngle(static_cast<double>(genD0.phi()) - genDstar.phi(), -0.5 * o2::constants::math::PI);

        //D0 and D* momenta and pair observables
        registry.fill(HIST("hMassD0DstarGen"), fourVectorGenPair.M());
        registry.fill(HIST("hPtD0DstarGen"), fourVectorGenPair.Pt());
        registry.fill(HIST("hMassVsPtD0DstarGen"), fourVectorGenPair.M(), fourVectorGenPair.Pt());
        registry.fill(HIST("hDeltaEtaGenPairs"), deltaEtaGen);
        registry.fill(HIST("hDeltaPhiGenPairs"), deltaPhiGen);
        registry.fill(HIST("hDeltaPhiVsDeltaEtaGenPairs"), deltaPhiGen, deltaEtaGen);

        registry.fill(HIST("hPtD0InSelectedGenPairs"), genD0.pt());
        registry.fill(HIST("hMassD0InSelectedGenPairs"), fourVectorGenD0.M());
        registry.fill(HIST("hEtaD0InSelectedGenPairs"), genD0.eta());
        registry.fill(HIST("hYD0InSelectedGenPairs"), fourVectorGenD0.Rapidity());

        registry.fill(HIST("hPtDstarInSelectedGenPairs"), genDstar.pt());
        registry.fill(HIST("hMassDstarInSelectedGenPairs"), fourVectorGenDstar.M());
        registry.fill(HIST("hEtaDstarInSelectedGenPairs"), genDstar.eta());
        registry.fill(HIST("hYDstarInSelectedGenPairs"), fourVectorGenDstar.Rapidity());

        if (storeCentrality || storeOccupancyAndIR) {
          const auto recoCollisions = [&]() {
            if constexpr (std::is_same_v<CollType, CollisionsWithMcLabelsCent>) {
              return collisions.sliceBy(colPerMcCollisionCent, genDstar.mcCollisionId());
            } else {
              return collisions.sliceBy(colPerMcCollision, genDstar.mcCollisionId());
            }
          }();

          double cent{-1.f};
          double occ{-1.f};
          unsigned numPvContributors = 0;

          //Use associated reconstructed collision with most PV contributors
          for (const auto& collision : recoCollisions) {
            if (collision.numContrib() <= numPvContributors) {
              continue;
            }
            numPvContributors = collision.numContrib();
            if (storeCentrality) {
              cent = getCentralityColl(collision, centEstimator);
            }
            if (storeOccupancyAndIR) {
              occ = getOccupancyColl(collision, occEstimator);
            }
          }

          std::array<double, 6> values {fourVectorGenPair.M(), fourVectorGenPair.Pt(), fourVectorGenPair.Rapidity()};
          std::size_t next = 3;
          if (storeCentrality) {
            values[next++] = cent;
            values[next++] = static_cast<double>(numPvContributors);
          }
          if (storeOccupancyAndIR) {
            values[next] = occ;
          }

          registry.get<THnSparse>(HIST("hSparseTccGen"))->Fill(values.data());
        }
      }
    }

    if (tracePairs.empty()) {
      return;
    }

    std::unordered_map<int64_t, int> mcIdByTrack;
    std::unordered_set<int> daughtersWithTracks;
    for (const auto& track : tracks) {
      if (!track.has_mcParticle()) {
        continue;
      }
      const int mcId = track.mcParticleId();
      if (wantedDaughters.find(mcId) != wantedDaughters.end()) {
        mcIdByTrack.emplace(track.globalIndex(), mcId);
        daughtersWithTracks.insert(mcId);
      }
    }

    const auto mcIdOf = [&mcIdByTrack](int64_t trackId) {
      const auto it = mcIdByTrack.find(trackId);
      return it == mcIdByTrack.end() ? -1 : it->second;
    };

    for (const auto& skimD0 : skimD0s) {
      if (!(skimD0.hfflag() & (1 << aod::hf_cand_2prong::DecayType::D0ToPiK))) {
        continue;
      }
      const auto key = daughterKey(mcIdOf(skimD0.prong0Id()), mcIdOf(skimD0.prong1Id()));
      if (auto match = traceD0.find(key); match != traceD0.end()) {
        match->second.skimmed = true;
      }
    }

    for (const auto& skimDstar : skimDstars) {
      const int softPiMcId = mcIdOf(skimDstar.prong0Id());
      if (softPiMcId < 0) {
        continue;
      }
      const auto skimD0 = skimD0s.rawIteratorAt(skimDstar.prongD0Id() - skimD0s.offset());
      const auto key = daughterKey(mcIdOf(skimD0.prong0Id()), mcIdOf(skimD0.prong1Id()));
      if (auto match = traceDstar.find({key[0], key[1], softPiMcId}); match != traceDstar.end()) {
        match->second.skimmed = true;
      }
    }

    for (const auto& d0 : d0Candidates) {
      const auto key = daughterKey(mcIdOf(d0.prong0Id()), mcIdOf(d0.prong1Id()));
      const auto match = traceD0.find(key);
      if (match == traceD0.end()) {
        continue;
      }

      const int sign = match->second.sign;
      const bool selected = sign > 0 ? d0.isSelD0() >= selectionFlagD0
                                    : d0.isSelD0bar() >= selectionFlagD0bar;
      double mass;
      if constexpr (ReconstructionType == aod::hf_cand::VertexerType::KfParticle) {
        mass = sign > 0 ? d0.kfGeoMassD0() : d0.kfGeoMassD0bar();
      } else {
        mass = sign > 0 ? HfHelper::invMassD0ToPiK(d0) : HfHelper::invMassD0barToKPi(d0);
      }

      const auto p = d0.pVector();
      match->second.candidates.push_back({d0.collisionId(), selected, static_cast<int>(d0.flagMcMatchRec()) == sign * channelD0, ROOT::Math::PxPyPzMVector{p[0], p[1], p[2], mass}});
    }

    for (const auto& dstar : dstarCandidates) {
      const int softPiMcId = mcIdOf(dstar.prongPiId());
      if (softPiMcId < 0) {
        continue;
      }
      const auto key = daughterKey(mcIdOf(dstar.prong0Id()), mcIdOf(dstar.prong1Id()));
      const auto match = traceDstar.find({key[0], key[1], softPiMcId});
      if (match == traceDstar.end()) {
        continue;
      }

      const int sign = match->second.sign;
      const bool selected = dstar.isSelDstarToD0Pi() && dstar.signSoftPi() * sign > 0;
      const double mass = sign > 0 ? dstar.invMassDstar() : dstar.invMassAntiDstar();
      const auto p = dstar.pVector();
      match->second.candidates.push_back({
        dstar.collisionId(), selected,
        static_cast<int>(dstar.flagMcMatchRec()) == sign * channelDstar,
        ROOT::Math::PxPyPzMVector{p[0], p[1], p[2], mass}});
    }

    const auto hasTrack = [&daughtersWithTracks](int mcId) {
      return daughtersWithTracks.find(mcId) != daughtersWithTracks.end();
    };

    for (const auto& [d0Key, dstarKey, genPt] : tracePairs) {
      const auto recordOutcome = [&](int lastStage) {
        for (int stage = 1; stage <= lastStage; ++stage) {
          registry.fill(HIST("hTccGenToRecoFlow"), static_cast<double>(stage));
        }
        // One entry per generated pair. The mean in each pT bin is the efficiency.
        registry.fill(HIST("hTccRecoEfficiencyVsPt"), genPt, lastStage == 11 ? 1. : 0.);
      };

      if (!std::all_of(d0Key.begin(), d0Key.end(), hasTrack) ||
          !std::all_of(dstarKey.begin(), dstarKey.end(), hasTrack)) {
        recordOutcome(1);
        continue;
      }

      const auto& d0 = traceD0.at(d0Key);
      const auto& dstar = traceDstar.at(dstarKey);
      if (!d0.skimmed) {
        recordOutcome(2);
        continue;
      }
      if (!dstar.skimmed) {
        recordOutcome(3);
        continue;
      }
      if (d0.candidates.empty()) {
        recordOutcome(4);
        continue;
      }
      if (dstar.candidates.empty()) {
        recordOutcome(5);
        continue;
      }

      int lastStage = 6;
      for (const auto& recoD0 : d0.candidates) {
        for (const auto& recoDstar : dstar.candidates) {
          if (recoD0.collisionId != recoDstar.collisionId) {
            continue;
          }
          lastStage = std::max(lastStage, 7);
          if (!recoDstar.selected) {
            continue;
          }
          lastStage = std::max(lastStage, 8);
          if (!recoD0.selected) {
            continue;
          }
          lastStage = std::max(lastStage, 9);
          const double y = (recoD0.p4 + recoDstar.p4).Rapidity();
          if (yTccRecoMax >= 0. && std::abs(y) > yTccRecoMax) {
            continue;
          }
          lastStage = std::max(lastStage, 10);
          if (recoD0.matched && recoDstar.matched) {
            lastStage = 11;
          }
        }
      }

      recordOutcome(lastStage);
    }
  }
  



  void processMcWithDCAFitterN(D0CandidatesMc const&,
                            DstarCandidatesMc const& dstarCandidates,
                            aod::McParticles const& mcParticles,
                            TracksSelQuality const& tracks,
                            CollisionsWithMcLabels const& collisions,
                            McCollisionsWithCentrality const& mcCollisions,
                            aod::BcFullInfos const& bcs,
                            aod::Hf2Prongs const& skimD0s,
                            aod::HfDstars const& skimDstars)
  {
    processMc<aod::hf_cand::VertexerType::DCAFitter, false>(selectedD0CandidatesMc, dstarCandidates, mcParticles, tracks, collisions, mcCollisions, bcs, skimD0s, skimDstars);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processMcWithDCAFitterN, "Process MC D0-Dstar pairs with DCAFitterN", false);

  void processMcWithDCAFitterNCent(D0CandidatesMc const&,
                                  DstarCandidatesMc const& dstarCandidates,
                                  aod::McParticles const& mcParticles,
                                  TracksSelQuality const& tracks,
                                  CollisionsWithMcLabelsCent const& collisions,
                                  McCollisionsWithCentrality const& mcCollisions,
                                  aod::BcFullInfos const& bcs,
                                  aod::Hf2Prongs const& skimD0s,
                                  aod::HfDstars const& skimDstars)
  {
    processMc<aod::hf_cand::VertexerType::DCAFitter, false>(selectedD0CandidatesMc, dstarCandidates, mcParticles, tracks, collisions, mcCollisions, bcs, skimD0s, skimDstars);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processMcWithDCAFitterNCent, "Process MC D0-Dstar pairs with DCAFitterN and centrality", false);

  void processMcWithKFParticle(D0CandidatesMcKF const&,
                              DstarCandidatesMc const& dstarCandidates,
                              aod::McParticles const& mcParticles,
                              TracksSelQuality const& tracks,
                              CollisionsWithMcLabels const& collisions,
                              McCollisionsWithCentrality const& mcCollisions,
                              aod::BcFullInfos const& bcs,
                              aod::Hf2Prongs const& skimD0s,
                              aod::HfDstars const& skimDstars)
  {
    processMc<aod::hf_cand::VertexerType::KfParticle, false>(selectedD0CandidatesMcKF, dstarCandidates, mcParticles, tracks, collisions, mcCollisions, bcs, skimD0s, skimDstars);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processMcWithKFParticle, "Process MC D0-Dstar pairs with KFParticle D0 reconstruction", false);
  // TODO: add processMcWithKFParticleCent

  void processMcWithDCAFitterNMl(D0CandidatesMlMc const&,
                                DstarCandidatesMc const& dstarCandidates,
                                aod::McParticles const& mcParticles,
                                TracksSelQuality const& tracks,
                                CollisionsWithMcLabels const& collisions,
                                McCollisionsWithCentrality const& mcCollisions,
                                aod::BcFullInfos const& bcs,
                                aod::Hf2Prongs const& skimD0s,
                                aod::HfDstars const& skimDstars)
  {
    processMc<aod::hf_cand::VertexerType::DCAFitter, true>(selectedD0CandidatesMlMc, dstarCandidates, mcParticles, tracks, collisions, mcCollisions, bcs, skimD0s, skimDstars);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processMcWithDCAFitterNMl, "Process MC D0-Dstar pairs with DCAFitterN and D0 ML information", false);

  void processMcWithDCAFitterNMlCent(D0CandidatesMlMc const&,
                                    DstarCandidatesMc const& dstarCandidates,
                                    aod::McParticles const& mcParticles,
                                    TracksSelQuality const& tracks,
                                    CollisionsWithMcLabelsCent const& collisions,
                                    McCollisionsWithCentrality const& mcCollisions,
                                    aod::BcFullInfos const& bcs,
                                    aod::Hf2Prongs const& skimD0s,
                                    aod::HfDstars const& skimDstars)
  {
    processMc<aod::hf_cand::VertexerType::DCAFitter, true>(selectedD0CandidatesMlMc, dstarCandidates, mcParticles, tracks, collisions, mcCollisions, bcs, skimD0s, skimDstars);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processMcWithDCAFitterNMlCent, "Process MC D0-Dstar pairs with DCAFitterN, D0 ML information and centrality", false);

  void processMcWithKFParticleMl(D0CandidatesMlMcKF const&,
                                DstarCandidatesMc const& dstarCandidates,
                                aod::McParticles const& mcParticles,
                                TracksSelQuality const& tracks,
                                CollisionsWithMcLabels const& collisions,
                                McCollisionsWithCentrality const& mcCollisions,
                                aod::BcFullInfos const& bcs,
                                aod::Hf2Prongs const& skimD0s,
                                aod::HfDstars const& skimDstars)
  {
    processMc<aod::hf_cand::VertexerType::KfParticle, true>(selectedD0CandidatesMlMcKF, dstarCandidates, mcParticles, tracks, collisions, mcCollisions, bcs, skimD0s, skimDstars);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processMcWithKFParticleMl, "Process MC D0-Dstar pairs with KFParticle D0 reconstruction and D0 ML information", false);
  // TODO: add the processMcWithKFParticleMlCent

  void processDataWithDCAFitterNWithUpc(soa::Join<aod::Collisions, aod::EvSels, aod::PVMults> const& collisions,
                                        aod::BcFullInfos const& bcs,
                                        D0Candidates const&,
                                        aod::TracksWExtra const&,
                                        aod::FT0s const& ft0s,
                                        aod::FV0As const& fv0as,
                                        aod::FDDs const& fdds,
                                        TracksWPid const& tracks,
                                        aod::Zdcs const& /*zdcs*/
  )
  {
    runAnalysisPerCollisionDataWithUpc<false>(collisions, selectedD0Candidates, bcs, ft0s, fv0as, fdds, tracks);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processDataWithDCAFitterNWithUpc, "Process real data with DCAFitterN w/o ML with UPC", false);

  void processDataWithDCAFitterNMlWithUpc(soa::Join<aod::Collisions, aod::EvSels, aod::PVMults> const& collisions,
                                          aod::BcFullInfos const& bcs,
                                          D0CandidatesMl const&,
                                          aod::TracksWExtra const&,
                                          aod::FT0s const& ft0s,
                                          aod::FV0As const& fv0as,
                                          aod::FDDs const& fdds,
                                          TracksWPid const& tracks,
                                          aod::Zdcs const& /*zdcs*/)
  {
    runAnalysisPerCollisionDataWithUpc<true>(collisions, selectedD0CandidatesMl, bcs, ft0s, fv0as, fdds, tracks);
  }
  PROCESS_SWITCH(HfTaskD0Dstar, processDataWithDCAFitterNMlWithUpc, "Process real data with DCAFitterN and ML with UPC", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HfTaskD0Dstar>(cfgc, TaskName{"hf-task-d0-dstar"})};
}
