#include <TCanvas.h>
#include <TCollection.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TProfile.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
TObject* getEfficiencyObject(TObject* parent, const char* name)
{
  if (auto* directory = dynamic_cast<TDirectory*>(parent)) {
    return directory->Get(name);
  }
  if (auto* collection = dynamic_cast<TCollection*>(parent)) {
    return collection->FindObject(name);
  }
  return nullptr;
}
}

void plotD0DstarEfficiency(
  const char* baseline = "work-efficiency-baseline/AnalysisResults.root",
  const char* noTopology = "work-efficiency-no-topology/AnalysisResults.root",
  const char* noPid = "work-efficiency-no-pid/AnalysisResults.root",
  const char* noKinematics = "work-efficiency-no-kinematics/AnalysisResults.root",
  const char* output = "D0DstarPairEfficiency.pdf",
  int rebin = 1)
{
  struct Run {
    const char* path;
    const char* label;
    int colour;
    int lineStyle;
    int markerStyle;
  };
  const std::array<Run, 4> runs{{
    {baseline, "Baseline", kBlack, 1, 20},
    {noTopology, "No topological cuts", kBlue + 1, 2, 21},
    {noPid, "No PID cuts", kRed + 1, 3, 22},
    {noKinematics, "No kinematic cuts", kGreen + 2, 4, 23}
  }};

  if (rebin < 1) {
    throw std::invalid_argument("rebin must be at least 1");
  }

  auto curves = std::make_unique<TMultiGraph>();
  auto legend = std::make_unique<TLegend>(0.55, 0.69, 0.89, 0.89);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);

  std::vector<double> referenceEdges;
  double ptMin = std::numeric_limits<double>::infinity();
  double ptMax = 0.;
  double maxEfficiency = 0.;

  for (const auto& run : runs) {
    TFile file(run.path, "READ");
    if (file.IsZombie()) {
      throw std::runtime_error(std::string("Cannot open ") + run.path);
    }

    auto* task = file.Get("hf-task-d0-dstar");
    auto* profile = dynamic_cast<TProfile*>(
      getEfficiencyObject(task, "hTccRecoEfficiencyVsPt"));
    if (!profile) {
      auto* registry = getEfficiencyObject(task, "registry");
      profile = dynamic_cast<TProfile*>(
        getEfficiencyObject(registry, "hTccRecoEfficiencyVsPt"));
    }
    if (!profile) {
      throw std::runtime_error(
        std::string("Missing hTccRecoEfficiencyVsPt in ") + run.path);
    }
    if (profile->GetNbinsX() % rebin != 0) {
      throw std::invalid_argument(
        std::string("rebin must divide the number of pT bins in ") + run.path);
    }
    if (rebin > 1) {
      profile->Rebin(rebin);
    }

    const auto* axis = profile->GetXaxis();
    std::vector<double> edges;
    for (int bin = 1; bin <= profile->GetNbinsX() + 1; ++bin) {
      edges.push_back(axis->GetBinLowEdge(bin));
    }
    if (referenceEdges.empty()) {
      referenceEdges = edges;
    } else if (edges.size() != referenceEdges.size() ||
               !std::equal(edges.begin(), edges.end(), referenceEdges.begin(),
                           [](double a, double b) { return std::abs(a - b) < 1.e-9; })) {
      throw std::runtime_error(
        std::string("pT bin edges differ from baseline in ") + run.path);
    }

    TGraph* segment = nullptr;
    TGraph* firstSegment = nullptr;
    for (int bin = 1; bin <= profile->GetNbinsX(); ++bin) {
      // Break the line across bins with no generated pairs.
      if (profile->GetBinEntries(bin) <= 0.) {
        segment = nullptr;
        continue;
      }
      if (!segment) {
        segment = new TGraph();
        segment->SetLineColor(run.colour);
        segment->SetLineStyle(run.lineStyle);
        segment->SetLineWidth(2);
        segment->SetMarkerColor(run.colour);
        segment->SetMarkerStyle(run.markerStyle);
        curves->Add(segment, "LP");
        if (!firstSegment) {
          firstSegment = segment;
        }
      }

      const double efficiency = profile->GetBinContent(bin);
      segment->AddPoint(axis->GetBinCenter(bin), efficiency);
      ptMin = std::min(ptMin, axis->GetBinLowEdge(bin));
      ptMax = std::max(ptMax, axis->GetBinUpEdge(bin));
      maxEfficiency = std::max(maxEfficiency, efficiency);
    }

    if (!firstSegment) {
      throw std::runtime_error(
        std::string("No generated pairs in the displayed pT bins in ") + run.path);
    }
    legend->AddEntry(firstSegment, run.label, "lp");
  }

  auto* canvas = new TCanvas("cD0DstarEfficiency", "D0-Dstar pair efficiency", 1000, 700);
  canvas->SetLeftMargin(0.13);
  canvas->SetBottomMargin(0.13);
  canvas->SetTicks(1, 1);
  canvas->DrawFrame(
    ptMin, 0., ptMax, std::max(0.01, 1.6 * maxEfficiency),
    "D^{0}D* pair efficiency;Generated pair #it{p}_{T} (GeV/#it{c});Reconstruction and selection efficiency");

  curves->SetBit(TObject::kCanDelete);
  legend->SetBit(TObject::kCanDelete);
  curves.release()->Draw("LP");
  legend.release()->Draw();
  canvas->SaveAs(output);
}