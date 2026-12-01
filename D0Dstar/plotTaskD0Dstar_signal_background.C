#include <TCanvas.h>
#include <TCollection.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TLegend.h>
#include <TLine.h>

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <TKey.h>

namespace d0dstarqa {

TObject* findObject(TObject* parent, const std::string& path)
{
  if (!parent) {
    return nullptr;
  }

  auto get = [&](const std::string& name) -> TObject* {
    if (auto* dir = dynamic_cast<TDirectory*>(parent)) {
      if (auto* obj = dir->GetList()->FindObject(name.c_str())) {
        return obj;
      }
      if (auto* key = dir->GetKey(name.c_str())) {
        return key->ReadObj();
      }
    }

    if (auto* list = dynamic_cast<TCollection*>(parent)) {
      return list->FindObject(name.c_str());
    }

    return nullptr;
  };

  // Try the full string as a literal ROOT key first.
  if (auto* obj = get(path)) {
    return obj;
  }

  // Try directory prefixes, including mixed layouts such as
  // a QA directory containing a key named "D0/Sig/m".
  for (auto slash = path.rfind('/'); slash != std::string::npos; ) {
    if (auto* child = get(path.substr(0, slash))) {
      if (auto* obj = findObject(child, path.substr(slash + 1))) {
        return obj;
      }
    }

    if (slash == 0) {
      break;
    }
    slash = path.rfind('/', slash - 1);
  }

  return nullptr;
}

std::unique_ptr<TH1> readSpectrum(TObject* registry,
                                  const std::string& path,
                                  const std::string& name,
                                  bool isPtSpectrum)
{
  auto* source = dynamic_cast<TH1*>(findObject(registry, path));
  if (!source) {
    throw std::runtime_error("Missing histogram " + path);
  }

  TH1* histogram = nullptr;

  if (isPtSpectrum && source->GetDimension() == 1) {
    // ptDstar is already a one-dimensional histogram.
    histogram = static_cast<TH1*>(source->Clone(name.c_str()));
  } else if (!isPtSpectrum && source->GetDimension() == 2) {
    // Project the cut observable onto x, including every pT bin on y.
    auto* source2D = static_cast<TH2*>(source);
    histogram = source2D->ProjectionX(name.c_str(), 0, source2D->GetNbinsY() + 1, "e");
  } else {
    throw std::runtime_error("Unexpected histogram dimension in " + path);
  }

  histogram->SetDirectory(nullptr);
  return std::unique_ptr<TH1>(histogram);
}

struct Comparison {
  std::string species;
  std::string key;
  std::unique_ptr<TH1> signal;
  std::unique_ptr<TH1> background;
};

void writePlot(Comparison& plot,
               TDirectory* histDir,
               TDirectory* plotDir,
               bool normalizeShapes)
{
  TH1& signal = *plot.signal;
  TH1& background = *plot.background;

  // Save the raw signal and background projections before scaling the display.
  histDir->WriteTObject(&signal, (plot.key + "_signal").c_str());
  histDir->WriteTObject(&background, (plot.key + "_background").c_str());

  const double signalCount = signal.Integral(1, signal.GetNbinsX());
  const double backgroundCount = background.Integral(1, background.GetNbinsX());

  if (normalizeShapes && signalCount > 0.) {
    signal.Scale(1. / signalCount);
  }
  if (normalizeShapes && backgroundCount > 0.) {
    background.Scale(1. / backgroundCount);
  }

  const std::string id = plot.species + "_" + plot.key;
  TCanvas canvas(("c_" + id).c_str(), id.c_str(), 1000, 750);
  canvas.SetLeftMargin(0.14);
  canvas.SetBottomMargin(0.12);
  canvas.SetTicks(1, 1);

  signal.SetStats(false);
  background.SetStats(false);

  const std::string title = plot.species == "D0"
                              ? "Reconstructed D^{0} and #bar{D}^{0}"
                              : "Reconstructed D*^{#pm}";

  signal.SetTitle((title + "  (" + plot.key + ")").c_str());
  signal.GetYaxis()->SetTitle(normalizeShapes ? "Fraction of in-range entries / bin" : "Entries / bin");

  signal.SetLineColor(kRed + 1);
  background.SetLineColor(kBlue + 1);
  signal.SetLineWidth(2);
  background.SetLineWidth(2);

  const double maximum = std::max(signal.GetMaximum(), background.GetMaximum());

  canvas.SetLogy(false);
  signal.SetMinimum(0.);
  signal.SetMaximum(maximum > 0. ? 1.15 * maximum : 1.);

  signal.Draw("HIST");
  background.Draw("HIST SAME");

  // Find where signal and background switch order on the displayed plot.
  int previousBin = 0;
  double previousDifference = 0.;
  double crossingX = 0.;
  double bestHeight = -1.;
  bool foundCrossing = false;

  for (int bin = 1; bin <= signal.GetNbinsX(); ++bin) {
    const double sig = signal.GetBinContent(bin);
    const double bkg = background.GetBinContent(bin);
    const double difference = sig - bkg;

    // An empty interval gives no information about a crossing.
    if (sig == 0. && bkg == 0.) {
      previousBin = 0;
      previousDifference = 0.;
      continue;
    }

    // If the curves coincide over populated bins, wait to see whether
    // they emerge on opposite sides of one another.
    if (difference == 0.) {
      continue;
    }

    if (previousBin > 0 && ((previousDifference > 0.) != (difference > 0.))) {
      const double leftEdge = signal.GetXaxis()->GetBinUpEdge(previousBin);
      const double rightEdge = signal.GetXaxis()->GetBinLowEdge(bin);

      // For adjacent bins the two edges are identical.
      // For an interval of equality, use its midpoint.
      const double x = 0.5 * (leftEdge + rightEdge);

      const double height = 0.5 * (signal.GetBinContent(previousBin) +
                                  background.GetBinContent(previousBin) +
                                  sig + bkg);

      if (height > bestHeight) {
        bestHeight = height;
        crossingX = x;
        foundCrossing = true;
      }
    }

    previousBin = bin;
    previousDifference = difference;
  }

  // Keep the line alive until the canvas is written to the output file.
  TLine crossingLine;
  if (foundCrossing) {
    crossingLine.SetX1(crossingX);
    crossingLine.SetX2(crossingX);
    crossingLine.SetY1(signal.GetMinimum());
    crossingLine.SetY2(signal.GetMaximum());
    crossingLine.SetLineColor(kGray + 2);
    crossingLine.SetLineStyle(2);
    crossingLine.SetLineWidth(2);
    crossingLine.Draw("SAME");

    std::cout << id << "  crossing at x = " << crossingX << '\n';
  }

  TLegend legend(0.57, 0.71, 0.89, 0.89);
  legend.SetFillStyle(0);
  legend.SetBorderSize(0);
  legend.AddEntry(&signal, "MC signal", "l");
  legend.AddEntry(&background, "MC background", "l");

  if (foundCrossing) {
    legend.AddEntry(&crossingLine,
                    normalizeShapes ? "Shape crossing" : "Count crossing",
                    "l");
  }

  legend.Draw();

  plotDir->WriteTObject(&canvas, plot.key.c_str());

  std::cout << id
            << "  in-range signal = " << signalCount
            << ", background = " << backgroundCount << '\n';
}

} // namespace d0dstarqa

void plotTaskD0Dstar_signal_background(const char* input = "AnalysisResults.root",
                                       const char* output = "D0DstarCutQA.root",
                                       bool normalizeShapes = true)
{
  namespace fs = std::filesystem;

  TFile inputFile(input, "READ");
  if (inputFile.IsZombie()) {
    throw std::runtime_error(std::string("Cannot open ") + input);
  }

  if (fs::exists(output) && fs::equivalent(input, output)) {
    throw std::runtime_error("Choose a separate output file.");
  }

  TObject* task = d0dstarqa::findObject(&inputFile, "hf-task-d0-dstar");
  if (!task) {
    throw std::runtime_error("Missing task directory hf-task-d0-dstar");
  }

  TObject* registry = d0dstarqa::findObject(task, "registry");

  if (!d0dstarqa::findObject(registry, "QA/D0/Sig/m")) {
  registry = task;
  }

  const std::vector<std::string> d0Cuts = {
    "m",
    "DCA",
    "cosThetaStar",
    "ptK",
    "ptPi",
    "d0K",
    "d0pi",
    "d0d0",
    "cpa",
    "cpaXY",
    "normDecLenXY",
    "decLen",
    "decLenXY",
    "normDauIPXY"
  };

  const std::vector<std::string> dstarCuts = {
    "ptDstar",
    "deltaM",
    "ptSoftPi",
    "d0SoftPi",
    "d0SoftPiNormalised"
  };

  // Read all 38 source histograms before opening the plot output file.
  std::vector<d0dstarqa::Comparison> plots;

  for (const std::string species : {"D0", "Dstar"}) {
    const auto& cuts = species == "D0" ? d0Cuts : dstarCuts;

    for (const auto& key : cuts) {
      const std::string prefix = "QA/" + species + "/";
      const std::string name = species + "_" + key;
      const bool isPtSpectrum = key == "ptDstar";

      plots.push_back({
        species,
        key,
        d0dstarqa::readSpectrum(registry, prefix + "Sig/" + key, name + "_signal", isPtSpectrum),
        d0dstarqa::readSpectrum(registry, prefix + "Bkg/" + key, name + "_background", isPtSpectrum)
      });
    }
  }

  TFile outputFile(output, "RECREATE");
  if (outputFile.IsZombie()) {
    throw std::runtime_error(std::string("Cannot create ") + output);
  }

  auto* histBase = outputFile.mkdir("histograms");
  auto* plotBase = outputFile.mkdir("plots");

  for (const std::string species : {"D0", "Dstar"}) {
    auto* histDir = histBase->mkdir(species.c_str());
    auto* plotDir = plotBase->mkdir(species.c_str());

    for (auto& plot : plots) {
      if (plot.species == species) {
        d0dstarqa::writePlot(plot, histDir, plotDir, normalizeShapes);
      }
    }
  }

  outputFile.Close();
  std::cout << "Wrote " << plots.size() << " overlays to " << output << '\n';
}