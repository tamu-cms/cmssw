#ifndef L1Trigger_CSCTriggerPrimitives_GEMCSCLUTAnalyzer_h
#define L1Trigger_CSCTriggerPrimitives_GEMCSCLUTAnalyzer_h

/** \class GEMCSCLUTAnalyzer
 *
 * Makes the lookup tables for the GEM-CSC integrated local trigger
 * in simulation and firmware
 *
 * authors: Sven Dildick (Rice University)
 */

#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/Framework/interface/ConsumesCollector.h"
#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/MuonDetId/interface/CSCTriggerNumbering.h"
#include "DataFormats/CSCDigi/interface/CSCConstants.h"
#include "CondFormats/CSCObjects/interface/CSCL1TPLookupTableME11ILT.h"
#include "CondFormats/CSCObjects/interface/CSCL1TPLookupTableME21ILT.h"
#include "Geometry/Records/interface/MuonGeometryRecord.h"
#include "Geometry/GEMGeometry/interface/GEMGeometry.h"
#include "Geometry/CSCGeometry/interface/CSCGeometry.h"
#include "Geometry/GEMGeometry/interface/GEMEtaPartitionSpecs.h"
#include "Geometry/CommonTopologies/interface/StripTopology.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>

class GEMCSCLUTAnalyzer : public edm::one::EDAnalyzer<> {
public:
  explicit GEMCSCLUTAnalyzer(const edm::ParameterSet&);
  ~GEMCSCLUTAnalyzer() override;

  void analyze(const edm::Event&, const edm::EventSetup&) override;

private:
  /// generate and print LUT
  void generateLUTs(const CSCDetId& id) const;
  void generateLUTsME11(const CSCDetId& id) const;
  void generateLUTsME21(const CSCDetId& id) const;
  void generatePerEndcapLUTsME11() const;
  void generatePerEndcapLUTsME21() const;
  int assignRoll(const std::vector<std::pair<double, double>>&, double eta) const;

  void gemRollToEtaLimitsLUT(const GEMChamber* gemChamber, std::vector<std::pair<double, double>>& lut) const;

  // create LUT: WG->(rollMin,rollMax)
  void cscWgToRollLUT(const std::vector<std::pair<double, double>>&,
                      const std::vector<std::pair<double, double>>&,
                      std::vector<std::pair<int, int>>&) const;

  // create LUT: WG->(etaMin,etaMax)
  void cscWgToEtaLimitsLUT(const CSCLayer*, std::vector<std::pair<double, double>>&) const;

  // create LUT: ES->pad
  void cscEsToGemPadLUT(
      const CSCLayer*, const GEMEtaPartition*, int minH, int maxH, std::vector<std::pair<int, int>>&) const;

  // create LUT: pad->HS
  void gemPadToCscHsLUT(const CSCLayer*, const GEMEtaPartition*, std::vector<int>&) const;

  // create LUT: pad->ES
  void gemPadToCscEsLUT(const CSCLayer*, const GEMEtaPartition*, std::vector<int>&) const;
  unsigned gemPadToCscEs(const CSCLayer*, const GEMEtaPartition*, unsigned pad) const;

  // create LUT: roll-> center wg
  void gemRollToCscWgLUT(const CSCLayer*, const GEMChamber*, std::vector<std::pair<int, int>>&) const;
  std::pair<unsigned, unsigned> gemRollToCscWgAtLocalX(const CSCLayer*, const GEMEtaPartition*, float localX) const;

  void writeIndexedLUT(const std::string& filename,
                       const std::vector<std::string>& headerLines,
                       const std::vector<unsigned>& values) const;

  edm::ESGetToken<GEMGeometry, MuonGeometryRecord> gemToken_;
  edm::ESGetToken<CSCGeometry, MuonGeometryRecord> cscToken_;

  bool generateLegacy1D_;
  bool generatePerEndcap_;
  std::set<std::string> perEndcapFormats_;
  std::string outputDir_;

  const GEMGeometry* gemGeometry_;
  const CSCGeometry* cscGeometry_;
};

#endif

GEMCSCLUTAnalyzer::GEMCSCLUTAnalyzer(const edm::ParameterSet& conf)
    : generateLegacy1D_(conf.getUntrackedParameter<bool>("generateLegacy1D", true)),
      generatePerEndcap_(conf.getUntrackedParameter<bool>("generatePerEndcap", false)),
      outputDir_(conf.getUntrackedParameter<std::string>("outputDir", ".")) {
  gemToken_ = esConsumes<GEMGeometry, MuonGeometryRecord>();
  cscToken_ = esConsumes<CSCGeometry, MuonGeometryRecord>();
  const auto formats = conf.getUntrackedParameter<std::vector<std::string>>("perEndcapFormats",
                                                                            {"2d", "3d", "3d_layer", "3d_roll", "4d"});
  perEndcapFormats_.insert(formats.begin(), formats.end());
}

GEMCSCLUTAnalyzer::~GEMCSCLUTAnalyzer() {}

void GEMCSCLUTAnalyzer::analyze(const edm::Event& ev, const edm::EventSetup& setup) {
  edm::ESHandle<GEMGeometry> h_gem = setup.getHandle(gemToken_);
  edm::ESHandle<CSCGeometry> h_csc = setup.getHandle(cscToken_);

  gemGeometry_ = &*h_gem;
  cscGeometry_ = &*h_csc;

  std::filesystem::create_directories(outputDir_);

  if (generateLegacy1D_) {
    // LUTs are made for ME1/1 and ME2/1, for even/odd
    // ME+1/1/1 (odd)
    generateLUTs(CSCDetId(1, 1, 1, 1));
    // ME+1/1/2 (even)
    generateLUTs(CSCDetId(1, 1, 1, 2));
    // ME+2/1/1 (odd)
    if (gemGeometry_->chamber(GEMDetId(1, 1, 2, 1, 1, 0)) != nullptr) {
      generateLUTs(CSCDetId(1, 2, 1, 1));
      // ME+2/1/2 (even)
      generateLUTs(CSCDetId(1, 2, 1, 2));
    }
  }

  if (generatePerEndcap_) {
    generatePerEndcapLUTsME11();
    generatePerEndcapLUTsME21();
  }
}

void GEMCSCLUTAnalyzer::generateLUTs(const CSCDetId& id) const {
  if (id.station() == 1)
    generateLUTsME11(id);
  if (id.station() == 2)
    generateLUTsME21(id);
}

void GEMCSCLUTAnalyzer::generateLUTsME11(const CSCDetId& id) const {
  // CSC trigger geometry
  const CSCDetId me1bId(id);
  const CSCDetId me1aId(id.endcap(), 1, 4, id.chamber());
  const CSCChamber* cscChamberME1b(cscGeometry_->chamber(me1bId));
  const CSCChamber* cscChamberME1a(cscGeometry_->chamber(me1aId));
  const CSCLayer* keyLayerME1b(cscChamberME1b->layer(3));
  const CSCLayer* keyLayerME1a(cscChamberME1a->layer(3));

  // GEM trigger geometry
  const GEMDetId gem_id_l1(id.zendcap(), 1, 1, 1, me1bId.chamber(), 0);
  const GEMDetId gem_id_l2(id.zendcap(), 1, 1, 2, me1bId.chamber(), 0);
  const GEMChamber* gemChamber_l1(gemGeometry_->chamber(gem_id_l1));
  const GEMChamber* gemChamber_l2(gemGeometry_->chamber(gem_id_l2));
  const GEMEtaPartition* randRoll(gemChamber_l1->etaPartition(4));

  // LUTs
  std::vector<std::pair<double, double>> gemRollEtaLimits_l1;
  std::vector<std::pair<double, double>> gemRollEtaLimits_l2;
  std::vector<std::pair<double, double>> cscWGToEtaLimits;
  std::vector<std::pair<int, int>> cscWgToGemRoll_l1;
  std::vector<std::pair<int, int>> cscWgToGemRoll_l2;
  std::vector<std::pair<int, int>> cscEsToGemPadME1a;
  std::vector<std::pair<int, int>> cscEsToGemPadME1b;
  std::vector<int> gemPadToCscEsME1a;
  std::vector<int> gemPadToCscEsME1b;
  std::vector<int> gemPadToCscHsME1a;
  std::vector<int> gemPadToCscHsME1b;
  std::vector<std::pair<int, int>> gemRollL1ToCscWg;
  std::vector<std::pair<int, int>> gemRollL2ToCscWg;

  gemRollToEtaLimitsLUT(gemChamber_l1, gemRollEtaLimits_l1);
  gemRollToEtaLimitsLUT(gemChamber_l2, gemRollEtaLimits_l2);
  cscWgToEtaLimitsLUT(keyLayerME1b, cscWGToEtaLimits);
  cscWgToRollLUT(cscWGToEtaLimits, gemRollEtaLimits_l1, cscWgToGemRoll_l1);
  cscWgToRollLUT(cscWGToEtaLimits, gemRollEtaLimits_l2, cscWgToGemRoll_l2);
  cscEsToGemPadLUT(keyLayerME1a, randRoll, 2, 94, cscEsToGemPadME1a);
  cscEsToGemPadLUT(keyLayerME1b, randRoll, 4, 124, cscEsToGemPadME1b);
  gemPadToCscHsLUT(keyLayerME1a, randRoll, gemPadToCscHsME1a);
  gemPadToCscHsLUT(keyLayerME1b, randRoll, gemPadToCscHsME1b);
  gemPadToCscEsLUT(keyLayerME1a, randRoll, gemPadToCscEsME1a);
  gemPadToCscEsLUT(keyLayerME1b, randRoll, gemPadToCscEsME1b);
  gemRollToCscWgLUT(keyLayerME1b, gemChamber_l1, gemRollL1ToCscWg);
  gemRollToCscWgLUT(keyLayerME1b, gemChamber_l2, gemRollL2ToCscWg);

  const std::string oddeven(id.chamber() % 2 == 0 ? "_even" : "_odd");

  unsigned i = 0;
  std::ofstream ofos;
  // simulation LUTs
  ofos.open("GEMCSCLUT_pad_hs_ME1a" + oddeven + ".txt");
  ofos << "#<header> v1.0 8 32 </header>\n";
  for (const auto& p : gemPadToCscHsME1a) {
    ofos << i << " " << p << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_pad_hs_ME1b" + oddeven + ".txt");
  ofos << "#<header> v1.0 8 32 </header>\n";
  i = 0;
  for (const auto& p : gemPadToCscHsME1b) {
    ofos << i << " " << p << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_pad_es_ME1a" + oddeven + ".txt");
  ofos << "#<header> v1.0 8 32 </header>\n";
  i = 0;
  for (const auto& p : gemPadToCscEsME1a) {
    ofos << i << " " << p << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_pad_es_ME1b" + oddeven + ".txt");
  ofos << "#<header> v1.0 8 32 </header>\n";
  i = 0;
  for (const auto& p : gemPadToCscEsME1b) {
    ofos << i << " " << p << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l1_min_wg_ME11" + oddeven + ".txt");
  ofos << "#<header> v1.0 3 32 </header>\n";
  i = 0;
  for (const auto& p : gemRollL1ToCscWg) {
    ofos << i << " " << p.first << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l1_max_wg_ME11" + oddeven + ".txt");
  ofos << "#<header> v1.0 3 32 </header>\n";
  i = 0;
  for (const auto& p : gemRollL1ToCscWg) {
    ofos << i << " " << p.second << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l2_min_wg_ME11" + oddeven + ".txt");
  ofos << "#<header> v1.0 3 32 </header>\n";
  i = 0;
  for (const auto& p : gemRollL2ToCscWg) {
    ofos << i << " " << p.first << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l2_max_wg_ME11" + oddeven + ".txt");
  ofos << "#<header> v1.0 3 32 </header>\n";
  i = 0;
  for (const auto& p : gemRollL2ToCscWg) {
    ofos << i << " " << p.second << std::endl;
    i++;
  }
  ofos.close();

  // firmware LUTs
  ofos.open("GEMCSCLUT_pad_hs_ME1a" + oddeven + ".mem");
  for (const auto& p : gemPadToCscHsME1a)
    ofos << std::hex << p << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_pad_hs_ME1b" + oddeven + ".mem");
  for (const auto& p : gemPadToCscHsME1b)
    ofos << std::hex << p << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_pad_es_ME1a" + oddeven + ".mem");
  for (const auto& p : gemPadToCscEsME1a)
    ofos << std::hex << p << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_pad_es_ME1b" + oddeven + ".mem");
  for (const auto& p : gemPadToCscEsME1b)
    ofos << std::hex << p << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l1_min_wg_ME11" + oddeven + ".mem");
  for (const auto& p : gemRollL1ToCscWg)
    ofos << std::hex << p.first << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l1_max_wg_ME11" + oddeven + ".mem");
  for (const auto& p : gemRollL1ToCscWg)
    ofos << std::hex << p.second << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l2_min_wg_ME11" + oddeven + ".mem");
  for (const auto& p : gemRollL2ToCscWg)
    ofos << std::hex << p.first << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l2_max_wg_ME11" + oddeven + ".mem");
  for (const auto& p : gemRollL2ToCscWg)
    ofos << std::hex << p.second << std::endl;
  ofos.close();
}

void GEMCSCLUTAnalyzer::generateLUTsME21(const CSCDetId& csc_id) const {
  const CSCChamber* cscChamber(cscGeometry_->chamber(csc_id));
  const CSCLayer* keyLayer(cscChamber->layer(3));

  // GEM trigger geometry
  const GEMDetId gem_id_l1(csc_id.zendcap(), 1, 2, 1, csc_id.chamber(), 0);
  const GEMDetId gem_id_l2(csc_id.zendcap(), 1, 2, 2, csc_id.chamber(), 0);
  const GEMChamber* gemChamber_l1(gemGeometry_->chamber(gem_id_l1));
  const GEMChamber* gemChamber_l2(gemGeometry_->chamber(gem_id_l2));
  const GEMEtaPartition* randRoll(gemChamber_l1->etaPartition(4));

  // LUTs
  std::vector<std::pair<double, double>> gemRollEtaLimits_l1;
  std::vector<std::pair<double, double>> gemRollEtaLimits_l2;
  std::vector<std::pair<double, double>> cscWGToEtaLimits;
  std::vector<std::pair<int, int>> cscWgToGemRoll_l1;
  std::vector<std::pair<int, int>> cscWgToGemRoll_l2;
  std::vector<std::pair<int, int>> cscEsToGemPad;
  std::vector<int> gemPadToCscHs;
  std::vector<int> gemPadToCscEs;
  std::vector<std::pair<int, int>> gemRollL1ToCscWg;
  std::vector<std::pair<int, int>> gemRollL2ToCscWg;

  gemRollToEtaLimitsLUT(gemChamber_l1, gemRollEtaLimits_l1);
  gemRollToEtaLimitsLUT(gemChamber_l2, gemRollEtaLimits_l2);
  cscWgToEtaLimitsLUT(keyLayer, cscWGToEtaLimits);
  cscWgToRollLUT(cscWGToEtaLimits, gemRollEtaLimits_l1, cscWgToGemRoll_l1);
  cscWgToRollLUT(cscWGToEtaLimits, gemRollEtaLimits_l2, cscWgToGemRoll_l2);
  cscEsToGemPadLUT(keyLayer, randRoll, 4, 155, cscEsToGemPad);
  gemPadToCscHsLUT(keyLayer, randRoll, gemPadToCscHs);
  gemPadToCscEsLUT(keyLayer, randRoll, gemPadToCscEs);
  gemRollToCscWgLUT(keyLayer, gemChamber_l1, gemRollL1ToCscWg);
  gemRollToCscWgLUT(keyLayer, gemChamber_l2, gemRollL2ToCscWg);

  const std::string oddeven(csc_id.chamber() % 2 == 0 ? "_even" : "_odd");

  unsigned i = 0;
  std::ofstream ofos;
  // simulation LUTs
  ofos.open("GEMCSCLUT_pad_hs_ME21" + oddeven + ".txt");
  ofos << "#<header> v1.0 9 32 </header>\n";
  for (const auto& p : gemPadToCscHs) {
    ofos << i << " " << p << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_pad_es_ME21" + oddeven + ".txt");
  ofos << "#<header> v1.0 9 32 </header>\n";
  i = 0;
  for (const auto& p : gemPadToCscEs) {
    ofos << i << " " << p << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l1_min_wg_ME21" + oddeven + ".txt");
  ofos << "#<header> v1.0 4 32 </header>\n";
  i = 0;
  for (const auto& p : gemRollL1ToCscWg) {
    ofos << i << " " << p.first << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l2_min_wg_ME21" + oddeven + ".txt");
  ofos << "#<header> v1.0 4 32 </header>\n";
  i = 0;
  for (const auto& p : gemRollL2ToCscWg) {
    ofos << i << " " << p.first << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l1_max_wg_ME21" + oddeven + ".txt");
  ofos << "#<header> v1.0 4 32 </header>\n";
  i = 0;
  for (const auto& p : gemRollL1ToCscWg) {
    ofos << i << " " << p.second << std::endl;
    i++;
  }
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l2_max_wg_ME21" + oddeven + ".txt");
  ofos << "#<header> v1.0 4 32 </header>\n";
  i = 0;
  for (const auto& p : gemRollL2ToCscWg) {
    ofos << i << " " << p.second << std::endl;
    i++;
  }
  ofos.close();

  // firmware LUTs
  ofos.open("GEMCSCLUT_pad_hs_ME21" + oddeven + ".mem");
  for (const auto& p : gemPadToCscHs)
    ofos << std::hex << p << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_pad_es_ME21" + oddeven + ".mem");
  for (const auto& p : gemPadToCscEs)
    ofos << std::hex << p << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l1_min_wg_ME21" + oddeven + ".mem");
  for (const auto& p : gemRollL1ToCscWg)
    ofos << std::hex << p.first << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l2_min_wg_ME21" + oddeven + ".mem");
  for (const auto& p : gemRollL2ToCscWg)
    ofos << std::hex << p.first << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l1_max_wg_ME21" + oddeven + ".mem");
  for (const auto& p : gemRollL1ToCscWg)
    ofos << std::hex << p.second << std::endl;
  ofos.close();

  ofos.open("GEMCSCLUT_roll_l2_max_wg_ME21" + oddeven + ".mem");
  for (const auto& p : gemRollL2ToCscWg)
    ofos << std::hex << p.second << std::endl;
  ofos.close();
}

int GEMCSCLUTAnalyzer::assignRoll(const std::vector<std::pair<double, double>>& lut, double eta) const {
  int result = -99;
  int iRoll = 0;
  for (const auto& p : lut) {
    iRoll++;
    const float minEta(p.first);
    const float maxEta(p.second);
    if (minEta <= std::abs(eta) and std::abs(eta) < maxEta) {
      result = iRoll;
      break;
    }
  }
  return result;
}

void GEMCSCLUTAnalyzer::gemRollToEtaLimitsLUT(const GEMChamber* gemChamber,
                                              std::vector<std::pair<double, double>>& lut) const {
  for (const auto& roll : gemChamber->etaPartitions()) {
    const float half_striplength(roll->specs()->specificTopology().stripLength() / 2.);
    const LocalPoint lp_top(0., half_striplength, 0.);
    const LocalPoint lp_bottom(0., -half_striplength, 0.);
    const GlobalPoint& gp_top(roll->toGlobal(lp_top));
    const GlobalPoint& gp_bottom(roll->toGlobal(lp_bottom));
    const double bottom_eta(std::abs(gp_bottom.eta()));
    const double top_eta(std::abs(gp_top.eta()));
    lut.emplace_back(std::min(bottom_eta, top_eta), std::max(bottom_eta, top_eta));
  }
}

void GEMCSCLUTAnalyzer::cscWgToRollLUT(const std::vector<std::pair<double, double>>& inLUT1,
                                       const std::vector<std::pair<double, double>>& inLUT2,
                                       std::vector<std::pair<int, int>>& outLUT) const {
  for (const auto& p : inLUT1) {
    double etaMin(p.first);
    double etaMax(p.second);
    outLUT.emplace_back(assignRoll(inLUT2, etaMin), assignRoll(inLUT2, etaMax));
  }
}

void GEMCSCLUTAnalyzer::cscWgToEtaLimitsLUT(const CSCLayer* keyLayer,
                                            std::vector<std::pair<double, double>>& lut) const {
  const CSCLayerGeometry* keyLayerGeometry(keyLayer->geometry());
  const int numberOfWG(keyLayerGeometry->numberOfWireGroups());
  for (int i = 0; i < numberOfWG; ++i) {
    const float middle_wire(keyLayerGeometry->middleWireOfGroup(i));
    const std::pair<LocalPoint, LocalPoint> wire_ends(keyLayerGeometry->wireTopology()->wireEnds(middle_wire));
    const GlobalPoint& gp_top(keyLayer->toGlobal(wire_ends.first));
    const GlobalPoint& gp_bottom(keyLayer->toGlobal(wire_ends.second));
    const double bottom_eta(std::abs(gp_bottom.eta()));
    const double top_eta(std::abs(gp_top.eta()));
    lut.emplace_back(std::min(bottom_eta, top_eta), std::max(bottom_eta, top_eta));
  }
}

void GEMCSCLUTAnalyzer::cscEsToGemPadLUT(const CSCLayer* keyLayer,
                                         const GEMEtaPartition* randRoll,
                                         int minH,
                                         int maxH,
                                         std::vector<std::pair<int, int>>& lut) const {
  const CSCLayerGeometry* keyLayerGeometry(keyLayer->geometry());
  auto nStrips(keyLayerGeometry->numberOfStrips());
  for (float i = 0; i < nStrips; i = i + 0.125) {
    const LocalPoint& lpCSC(keyLayerGeometry->topology()->localPosition(i));
    const GlobalPoint& gp(keyLayer->toGlobal(lpCSC));
    const LocalPoint& lpGEM(randRoll->toLocal(gp));
    const float pad(randRoll->pad(lpGEM));
    lut.emplace_back(std::floor(pad), std::ceil(pad));
  }
}

void GEMCSCLUTAnalyzer::gemPadToCscHsLUT(const CSCLayer* keyLayer,
                                         const GEMEtaPartition* randRoll,
                                         std::vector<int>& lut) const {
  int offset(0);
  if (keyLayer->id().ring() == 4)
    offset = 64;
  const int nGEMPads(randRoll->npads());
  const CSCLayerGeometry* keyLayerGeometry(keyLayer->geometry());
  for (int i = 0; i < nGEMPads; ++i) {
    const LocalPoint& lpGEM(randRoll->centreOfPad(i));
    const GlobalPoint& gp(randRoll->toGlobal(lpGEM));
    const LocalPoint& lpCSC(keyLayer->toLocal(gp));
    const float strip(keyLayerGeometry->strip(lpCSC));
    lut.push_back(int((strip + offset) * 2));
  }
}

void GEMCSCLUTAnalyzer::gemPadToCscEsLUT(const CSCLayer* keyLayer,
                                         const GEMEtaPartition* randRoll,
                                         std::vector<int>& lut) const {
  int offset(0);
  if (keyLayer->id().ring() == 4)
    offset = CSCConstants::NUM_STRIPS_ME1B;
  const int nGEMPads(randRoll->npads());
  const CSCLayerGeometry* keyLayerGeometry(keyLayer->geometry());
  for (int i = 0; i < nGEMPads; ++i) {
    const LocalPoint& lpGEM(randRoll->centreOfPad(i));
    const GlobalPoint& gp(randRoll->toGlobal(lpGEM));
    const LocalPoint& lpCSC(keyLayer->toLocal(gp));
    const float strip(keyLayerGeometry->strip(lpCSC));
    lut.push_back(int((strip + offset) * 8));
  }
}

void GEMCSCLUTAnalyzer::gemRollToCscWgLUT(const CSCLayer* keyLayer,
                                          const GEMChamber* gemChamber,
                                          std::vector<std::pair<int, int>>& lut) const {
  const CSCLayerGeometry* keyLayerGeometry(keyLayer->geometry());
  for (const auto& roll : gemChamber->etaPartitions()) {
    const float half_striplength(roll->specs()->specificTopology().stripLength() / 2.);
    const LocalPoint lp_top(0., half_striplength, 0.);
    const LocalPoint lp_bottom(0., -half_striplength, 0.);

    const GlobalPoint& gp_top(roll->toGlobal(lp_top));
    const GlobalPoint& gp_bottom(roll->toGlobal(lp_bottom));

    const LocalPoint& lp_csc_top(keyLayer->toLocal(gp_top));
    const LocalPoint& lp_csc_bottom(keyLayer->toLocal(gp_bottom));

    const int wire_top(keyLayerGeometry->nearestWire(lp_csc_top));
    const int wire_bottom(keyLayerGeometry->nearestWire(lp_csc_bottom));

    int wg_top(keyLayerGeometry->wireGroup(wire_top));
    int wg_bottom(keyLayerGeometry->wireGroup(wire_bottom));

    // override for cases when the function "wireGroup" fails to provide the
    // wiregroup number
    const int GEM_layer = roll->id().layer();
    const int GEM_roll = roll->id().roll();
    if (roll->isGE21() and GEM_layer == 1) {
      // L1 - max
      if (GEM_roll == 10)
        wg_top = 45;
      // L1 - min
      if (GEM_roll == 4)
        wg_bottom = 80;
      if (GEM_roll == 9)
        wg_bottom = 46;
    }
    lut.emplace_back(wg_bottom, wg_top);
  }
}
void GEMCSCLUTAnalyzer::writeIndexedLUT(const std::string& filename,
                                        const std::vector<std::string>& headerLines,
                                        const std::vector<unsigned>& values) const {
  const std::filesystem::path fullPath = std::filesystem::path(outputDir_) / filename;
  std::ofstream ofos(fullPath);
  for (const auto& line : headerLines) {
    ofos << "# " << line << "\n";
  }
  for (size_t i = 0; i < values.size(); ++i) {
    ofos << i << " " << values[i] << "\n";
  }
}

unsigned GEMCSCLUTAnalyzer::gemPadToCscEs(const CSCLayer* keyLayer, const GEMEtaPartition* roll, unsigned pad) const {
  int offset(0);
  if (keyLayer->id().ring() == 4)
    offset = CSCConstants::NUM_STRIPS_ME1B;
  const CSCLayerGeometry* keyLayerGeometry(keyLayer->geometry());
  const LocalPoint lpGEM(roll->centreOfPad(static_cast<int>(pad)));
  const GlobalPoint gp(roll->toGlobal(lpGEM));
  const LocalPoint lpCSC(keyLayer->toLocal(gp));
  const float strip(keyLayerGeometry->strip(lpCSC));
  return static_cast<unsigned>(std::max(0, static_cast<int>((strip + offset) * 8)));
}

std::pair<unsigned, unsigned> GEMCSCLUTAnalyzer::gemRollToCscWgAtLocalX(const CSCLayer* keyLayer,
                                                                        const GEMEtaPartition* roll,
                                                                        float localX) const {
  const CSCLayerGeometry* keyLayerGeometry(keyLayer->geometry());
  const float half_striplength(roll->specs()->specificTopology().stripLength() / 2.);
  const LocalPoint lp_top(localX, half_striplength, 0.);
  const LocalPoint lp_bottom(localX, -half_striplength, 0.);

  const GlobalPoint gp_top(roll->toGlobal(lp_top));
  const GlobalPoint gp_bottom(roll->toGlobal(lp_bottom));

  const LocalPoint lp_csc_top(keyLayer->toLocal(gp_top));
  const LocalPoint lp_csc_bottom(keyLayer->toLocal(gp_bottom));

  const int wire_top(keyLayerGeometry->nearestWire(lp_csc_top));
  const int wire_bottom(keyLayerGeometry->nearestWire(lp_csc_bottom));

  int wg_top(keyLayerGeometry->wireGroup(wire_top));
  int wg_bottom(keyLayerGeometry->wireGroup(wire_bottom));

  const int GEM_layer = roll->id().layer();
  const int GEM_roll = roll->id().roll();
  if (roll->isGE21() and GEM_layer == 1) {
    if (GEM_roll == 10 && wg_top == 0)
      wg_top = 45;
    if (GEM_roll == 4 && wg_bottom == 0)
      wg_bottom = 80;
    if (GEM_roll == 9 && wg_bottom == 0)
      wg_bottom = 46;
  }
  const unsigned minWg = static_cast<unsigned>(std::max(0, std::min(wg_bottom, wg_top)));
  const unsigned maxWg = static_cast<unsigned>(std::max(0, std::max(wg_bottom, wg_top)));
  return {minWg, maxWg};
}

void GEMCSCLUTAnalyzer::generatePerEndcapLUTsME11() const {
  using L = CSCL1TPLookupTableME11ILT::GEMLayout;
  const bool do2D = perEndcapFormats_.count("2d") > 0;
  const bool do3DLayer = perEndcapFormats_.count("3d_layer") > 0;
  const bool do3DRoll = perEndcapFormats_.count("3d_roll") > 0;
  const bool do3DWg = perEndcapFormats_.count("3d") > 0 || do3DLayer || do3DRoll;
  const bool do4D = perEndcapFormats_.count("4d") > 0;

  for (unsigned endcap : {1u, 2u}) {
    const int zendcap = (endcap == 1) ? 1 : -1;
    const std::string ecTag = (endcap == 1) ? "positive_endcap" : "negative_endcap";
    const std::string ecLabel = (endcap == 1) ? "positive endcap" : "negative endcap";

    std::vector<unsigned> padEs1a2D(do2D ? L::size2DPad : 0, 0);
    std::vector<unsigned> padEs1b2D(do2D ? L::size2DPad : 0, 0);
    std::vector<unsigned> padEs1a3DLayer(do3DLayer ? L::size3DLayerPad : 0, 0);
    std::vector<unsigned> padEs1b3DLayer(do3DLayer ? L::size3DLayerPad : 0, 0);
    std::vector<unsigned> padEs1a3DRoll(do3DRoll ? L::size3DRollPad : 0, 0);
    std::vector<unsigned> padEs1b3DRoll(do3DRoll ? L::size3DRollPad : 0, 0);
    std::vector<unsigned> padEs1a4D(do4D ? L::size4D : 0, 0);
    std::vector<unsigned> padEs1b4D(do4D ? L::size4D : 0, 0);

    std::vector<unsigned> minWg2D(do2D ? L::size2D : 0, 0);
    std::vector<unsigned> maxWg2D(do2D ? L::size2D : 0, 0);
    std::vector<unsigned> minWg3D(do3DWg ? L::size3D : 0, 0);
    std::vector<unsigned> maxWg3D(do3DWg ? L::size3D : 0, 0);
    std::vector<unsigned> minWg4D(do4D ? L::size4D : 0, 0);
    std::vector<unsigned> maxWg4D(do4D ? L::size4D : 0, 0);

    for (unsigned chamber = 1; chamber <= L::nChambers; ++chamber) {
      const CSCLayer* keyLayerME1b = cscGeometry_->chamber(CSCDetId(endcap, 1, 1, chamber))->layer(3);
      const CSCLayer* keyLayerME1a = cscGeometry_->chamber(CSCDetId(endcap, 1, 4, chamber))->layer(3);

      for (unsigned layer = 1; layer <= L::nLayers; ++layer) {
        const GEMChamber* gemChamber = gemGeometry_->chamber(GEMDetId(zendcap, 1, 1, layer, chamber, 0));
        if (gemChamber == nullptr) {
          throw cms::Exception("InvalidGeometry")
              << "Missing GE1/1 chamber (region=" << zendcap << ", layer=" << layer << ", ch=" << chamber << ")";
        }

        if (do2D && layer == 1) {
          const GEMEtaPartition* refRoll = gemChamber->etaPartition(4);
          for (unsigned pad = 0; pad < L::nPads; ++pad) {
            const unsigned idx = L::getIdx2DPad(chamber, pad);
            padEs1a2D[idx] = gemPadToCscEs(keyLayerME1a, refRoll, pad);
            padEs1b2D[idx] = gemPadToCscEs(keyLayerME1b, refRoll, pad);
          }
        }
        if (do3DLayer) {
          const GEMEtaPartition* refRoll = gemChamber->etaPartition(4);
          for (unsigned pad = 0; pad < L::nPads; ++pad) {
            const unsigned idx = L::getIdx3DLayerPad(chamber, layer, pad);
            padEs1a3DLayer[idx] = gemPadToCscEs(keyLayerME1a, refRoll, pad);
            padEs1b3DLayer[idx] = gemPadToCscEs(keyLayerME1b, refRoll, pad);
          }
        }

        for (unsigned roll = 1; roll <= L::nRolls; ++roll) {
          const GEMEtaPartition* etaPart = gemChamber->etaPartition(roll);
          if (do2D && layer == 1) {
            const auto [minWg, maxWg] = gemRollToCscWgAtLocalX(keyLayerME1b, etaPart, 0.f);
            const unsigned idx = L::getIdx2D(chamber, roll);
            minWg2D[idx] = minWg;
            maxWg2D[idx] = maxWg;
          }
          if (do3DWg) {
            const auto [minWg, maxWg] = gemRollToCscWgAtLocalX(keyLayerME1b, etaPart, 0.f);
            const unsigned idx = L::getIdx3D(chamber, roll, layer);
            minWg3D[idx] = minWg;
            maxWg3D[idx] = maxWg;
          }
          if (do3DRoll && layer == 1) {
            for (unsigned pad = 0; pad < L::nPads; ++pad) {
              const unsigned idx = L::getIdx3DRollPad(chamber, roll, pad);
              padEs1a3DRoll[idx] = gemPadToCscEs(keyLayerME1a, etaPart, pad);
              padEs1b3DRoll[idx] = gemPadToCscEs(keyLayerME1b, etaPart, pad);
            }
          }
          if (do4D) {
            for (unsigned pad = 0; pad < L::nPads; ++pad) {
              const unsigned idx = L::getIdx4D(chamber, roll, layer, pad);
              padEs1a4D[idx] = gemPadToCscEs(keyLayerME1a, etaPart, pad);
              padEs1b4D[idx] = gemPadToCscEs(keyLayerME1b, etaPart, pad);
              const float padX = etaPart->centreOfPad(static_cast<int>(pad)).x();
              const auto [minWg, maxWg] = gemRollToCscWgAtLocalX(keyLayerME1b, etaPart, padX);
              minWg4D[idx] = minWg;
              maxWg4D[idx] = maxWg;
            }
          }
        }
      }
    }

    if (do2D) {
      writeIndexedLUT("GEMCSCLUT_pad_es_ME1a_" + ecTag + "_2d.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME1a " + ecLabel + " (2D format)",
                       "Index: 192*(chamber-1)+pad, chamber in [1,36], pad in [0,191]",
                       "Value: CSC 1/8-strip number"},
                      padEs1a2D);
      writeIndexedLUT("GEMCSCLUT_pad_es_ME1b_" + ecTag + "_2d.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME1b " + ecLabel + " (2D format)",
                       "Index: 192*(chamber-1)+pad, chamber in [1,36], pad in [0,191]",
                       "Value: CSC 1/8-strip number"},
                      padEs1b2D);
      writeIndexedLUT("GEMCSCLUT_roll_min_wg_ME11_" + ecTag + "_2d.txt",
                      {"GEM roll to CSC min wiregroup LUT for ME11 " + ecLabel + " (2D format)",
                       "Index: 8*(chamber-1)+(roll-1), chamber in [1,36], roll in [1,8]",
                       "Value: CSC wiregroup"},
                      minWg2D);
      writeIndexedLUT("GEMCSCLUT_roll_max_wg_ME11_" + ecTag + "_2d.txt",
                      {"GEM roll to CSC max wiregroup LUT for ME11 " + ecLabel + " (2D format)",
                       "Index: 8*(chamber-1)+(roll-1), chamber in [1,36], roll in [1,8]",
                       "Value: CSC wiregroup"},
                      maxWg2D);
    }
    if (do3DLayer) {
      writeIndexedLUT("GEMCSCLUT_pad_es_ME1a_" + ecTag + "_3d_layer.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME1a " + ecLabel + " (3D chamber x layer x pad format)",
                       "Index: 384*(chamber-1)+192*(layer-1)+pad, chamber in [1,36], layer in [1,2], pad in [0,191]",
                       "Value: CSC 1/8-strip number"},
                      padEs1a3DLayer);
      writeIndexedLUT("GEMCSCLUT_pad_es_ME1b_" + ecTag + "_3d_layer.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME1b " + ecLabel + " (3D chamber x layer x pad format)",
                       "Index: 384*(chamber-1)+192*(layer-1)+pad, chamber in [1,36], layer in [1,2], pad in [0,191]",
                       "Value: CSC 1/8-strip number"},
                      padEs1b3DLayer);
    }
    if (do3DRoll) {
      writeIndexedLUT("GEMCSCLUT_pad_es_ME1a_" + ecTag + "_3d_roll.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME1a " + ecLabel + " (3D chamber x roll x pad format)",
                       "Index: 1536*(chamber-1)+192*(roll-1)+pad, chamber in [1,36], roll in [1,8], pad in [0,191]",
                       "Value: CSC 1/8-strip number"},
                      padEs1a3DRoll);
      writeIndexedLUT("GEMCSCLUT_pad_es_ME1b_" + ecTag + "_3d_roll.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME1b " + ecLabel + " (3D chamber x roll x pad format)",
                       "Index: 1536*(chamber-1)+192*(roll-1)+pad, chamber in [1,36], roll in [1,8], pad in [0,191]",
                       "Value: CSC 1/8-strip number"},
                      padEs1b3DRoll);
    }
    if (do3DWg) {
      writeIndexedLUT("GEMCSCLUT_roll_min_wg_ME11_" + ecTag + "_3d.txt",
                      {"GEM roll to CSC min wiregroup LUT for ME11 " + ecLabel + " (3D format)",
                       "Index: 16*(chamber-1)+2*(roll-1)+(layer-1), chamber in [1,36], roll in [1,8], layer in [1,2]",
                       "Value: CSC wiregroup"},
                      minWg3D);
      writeIndexedLUT("GEMCSCLUT_roll_max_wg_ME11_" + ecTag + "_3d.txt",
                      {"GEM roll to CSC max wiregroup LUT for ME11 " + ecLabel + " (3D format)",
                       "Index: 16*(chamber-1)+2*(roll-1)+(layer-1), chamber in [1,36], roll in [1,8], layer in [1,2]",
                       "Value: CSC wiregroup"},
                      maxWg3D);
    }
    if (do4D) {
      writeIndexedLUT("GEMCSCLUT_pad_es_ME1a_" + ecTag + "_4d.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME1a " + ecLabel + " (4D format)",
                       "Index: 3072*(chamber-1)+384*(roll-1)+192*(layer-1)+pad",
                       "chamber in [1,36], roll in [1,8], layer in [1,2], pad in [0,191]",
                       "Value: CSC 1/8-strip number"},
                      padEs1a4D);
      writeIndexedLUT("GEMCSCLUT_pad_es_ME1b_" + ecTag + "_4d.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME1b " + ecLabel + " (4D format)",
                       "Index: 3072*(chamber-1)+384*(roll-1)+192*(layer-1)+pad",
                       "chamber in [1,36], roll in [1,8], layer in [1,2], pad in [0,191]",
                       "Value: CSC 1/8-strip number"},
                      padEs1b4D);
      writeIndexedLUT("GEMCSCLUT_roll_min_wg_ME11_" + ecTag + "_4d.txt",
                      {"GEM roll to CSC min wiregroup LUT for ME11 " + ecLabel + " (4D format)",
                       "Index: 3072*(chamber-1)+384*(roll-1)+192*(layer-1)+pad",
                       "chamber in [1,36], roll in [1,8], layer in [1,2], pad in [0,191]",
                       "Value: CSC wiregroup"},
                      minWg4D);
      writeIndexedLUT("GEMCSCLUT_roll_max_wg_ME11_" + ecTag + "_4d.txt",
                      {"GEM roll to CSC max wiregroup LUT for ME11 " + ecLabel + " (4D format)",
                       "Index: 3072*(chamber-1)+384*(roll-1)+192*(layer-1)+pad",
                       "chamber in [1,36], roll in [1,8], layer in [1,2], pad in [0,191]",
                       "Value: CSC wiregroup"},
                      maxWg4D);
    }
  }
}

void GEMCSCLUTAnalyzer::generatePerEndcapLUTsME21() const {
  if (gemGeometry_->chamber(GEMDetId(1, 1, 2, 1, 1, 0)) == nullptr) {
    edm::LogInfo("GEMCSCLUTAnalyzer") << "GE2/1 not present in geometry; skipping per-endcap ME2/1 LUT generation.";
    return;
  }

  using L = CSCL1TPLookupTableME21ILT::GEMLayout;
  const bool do2D = perEndcapFormats_.count("2d") > 0;
  const bool do3DLayer = perEndcapFormats_.count("3d_layer") > 0;
  const bool do3DRoll = perEndcapFormats_.count("3d_roll") > 0;
  const bool do3DWg = perEndcapFormats_.count("3d") > 0 || do3DLayer || do3DRoll;
  const bool do4D = perEndcapFormats_.count("4d") > 0;

  for (unsigned endcap : {1u, 2u}) {
    const int zendcap = (endcap == 1) ? 1 : -1;
    const std::string ecTag = (endcap == 1) ? "positive_endcap" : "negative_endcap";
    const std::string ecLabel = (endcap == 1) ? "positive endcap" : "negative endcap";

    std::vector<unsigned> padEs2D(do2D ? L::size2DPad : 0, 0);
    std::vector<unsigned> padEs3DLayer(do3DLayer ? L::size3DLayerPad : 0, 0);
    std::vector<unsigned> padEs3DRoll(do3DRoll ? L::size3DRollPad : 0, 0);
    std::vector<unsigned> padEs4D(do4D ? L::size4D : 0, 0);

    std::vector<unsigned> minWg2D(do2D ? L::size2D : 0, 0);
    std::vector<unsigned> maxWg2D(do2D ? L::size2D : 0, 0);
    std::vector<unsigned> minWg3D(do3DWg ? L::size3D : 0, 0);
    std::vector<unsigned> maxWg3D(do3DWg ? L::size3D : 0, 0);
    std::vector<unsigned> minWg4D(do4D ? L::size4D : 0, 0);
    std::vector<unsigned> maxWg4D(do4D ? L::size4D : 0, 0);

    for (unsigned chamber = 1; chamber <= L::nChambers; ++chamber) {
      const CSCLayer* keyLayer = cscGeometry_->chamber(CSCDetId(endcap, 2, 1, chamber))->layer(3);

      for (unsigned layer = 1; layer <= L::nLayers; ++layer) {
        const GEMChamber* gemChamber = gemGeometry_->chamber(GEMDetId(zendcap, 1, 2, layer, chamber, 0));
        if (gemChamber == nullptr) {
          throw cms::Exception("InvalidGeometry")
              << "Missing GE2/1 chamber (region=" << zendcap << ", layer=" << layer << ", ch=" << chamber << ")";
        }

        if (do2D && layer == 1) {
          const GEMEtaPartition* refRoll = gemChamber->etaPartition(4);
          for (unsigned pad = 0; pad < L::nPads; ++pad) {
            padEs2D[L::getIdx2DPad(chamber, pad)] = gemPadToCscEs(keyLayer, refRoll, pad);
          }
        }
        if (do3DLayer) {
          const GEMEtaPartition* refRoll = gemChamber->etaPartition(4);
          for (unsigned pad = 0; pad < L::nPads; ++pad) {
            padEs3DLayer[L::getIdx3DLayerPad(chamber, layer, pad)] = gemPadToCscEs(keyLayer, refRoll, pad);
          }
        }

        for (unsigned roll = 1; roll <= L::nRolls; ++roll) {
          const GEMEtaPartition* etaPart = gemChamber->etaPartition(roll);
          if (do2D && layer == 1) {
            const auto [minWg, maxWg] = gemRollToCscWgAtLocalX(keyLayer, etaPart, 0.f);
            const unsigned idx = L::getIdx2D(chamber, roll);
            minWg2D[idx] = minWg;
            maxWg2D[idx] = maxWg;
          }
          if (do3DWg) {
            const auto [minWg, maxWg] = gemRollToCscWgAtLocalX(keyLayer, etaPart, 0.f);
            const unsigned idx = L::getIdx3D(chamber, roll, layer);
            minWg3D[idx] = minWg;
            maxWg3D[idx] = maxWg;
          }
          if (do3DRoll && layer == 1) {
            for (unsigned pad = 0; pad < L::nPads; ++pad) {
              padEs3DRoll[L::getIdx3DRollPad(chamber, roll, pad)] = gemPadToCscEs(keyLayer, etaPart, pad);
            }
          }
          if (do4D) {
            for (unsigned pad = 0; pad < L::nPads; ++pad) {
              const unsigned idx = L::getIdx4D(chamber, roll, layer, pad);
              padEs4D[idx] = gemPadToCscEs(keyLayer, etaPart, pad);
              const float padX = etaPart->centreOfPad(static_cast<int>(pad)).x();
              const auto [minWg, maxWg] = gemRollToCscWgAtLocalX(keyLayer, etaPart, padX);
              minWg4D[idx] = minWg;
              maxWg4D[idx] = maxWg;
            }
          }
        }
      }
    }

    if (do2D) {
      writeIndexedLUT("GEMCSCLUT_pad_es_ME21_" + ecTag + "_2d.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME21 " + ecLabel + " (2D format)",
                       "Index: 384*(chamber-1)+pad, chamber in [1,18], pad in [0,383]",
                       "Value: CSC 1/8-strip number"},
                      padEs2D);
      writeIndexedLUT("GEMCSCLUT_roll_min_wg_ME21_" + ecTag + "_2d.txt",
                      {"GEM roll to CSC min wiregroup LUT for ME21 " + ecLabel + " (2D format)",
                       "Index: 16*(chamber-1)+(roll-1), chamber in [1,18], roll in [1,16]",
                       "Value: CSC wiregroup"},
                      minWg2D);
      writeIndexedLUT("GEMCSCLUT_roll_max_wg_ME21_" + ecTag + "_2d.txt",
                      {"GEM roll to CSC max wiregroup LUT for ME21 " + ecLabel + " (2D format)",
                       "Index: 16*(chamber-1)+(roll-1), chamber in [1,18], roll in [1,16]",
                       "Value: CSC wiregroup"},
                      maxWg2D);
    }
    if (do3DLayer) {
      writeIndexedLUT("GEMCSCLUT_pad_es_ME21_" + ecTag + "_3d_layer.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME21 " + ecLabel + " (3D chamber x layer x pad format)",
                       "Index: 768*(chamber-1)+384*(layer-1)+pad, chamber in [1,18], layer in [1,2], pad in [0,383]",
                       "Value: CSC 1/8-strip number"},
                      padEs3DLayer);
    }
    if (do3DRoll) {
      writeIndexedLUT("GEMCSCLUT_pad_es_ME21_" + ecTag + "_3d_roll.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME21 " + ecLabel + " (3D chamber x roll x pad format)",
                       "Index: 6144*(chamber-1)+384*(roll-1)+pad, chamber in [1,18], roll in [1,16], pad in [0,383]",
                       "Value: CSC 1/8-strip number"},
                      padEs3DRoll);
    }
    if (do3DWg) {
      writeIndexedLUT("GEMCSCLUT_roll_min_wg_ME21_" + ecTag + "_3d.txt",
                      {"GEM roll to CSC min wiregroup LUT for ME21 " + ecLabel + " (3D format)",
                       "Index: 32*(chamber-1)+2*(roll-1)+(layer-1), chamber in [1,18], roll in [1,16], layer in [1,2]",
                       "Value: CSC wiregroup"},
                      minWg3D);
      writeIndexedLUT("GEMCSCLUT_roll_max_wg_ME21_" + ecTag + "_3d.txt",
                      {"GEM roll to CSC max wiregroup LUT for ME21 " + ecLabel + " (3D format)",
                       "Index: 32*(chamber-1)+2*(roll-1)+(layer-1), chamber in [1,18], roll in [1,16], layer in [1,2]",
                       "Value: CSC wiregroup"},
                      maxWg3D);
    }
    if (do4D) {
      writeIndexedLUT("GEMCSCLUT_pad_es_ME21_" + ecTag + "_4d.txt",
                      {"GEM pad to CSC 1/8-strip LUT for ME21 " + ecLabel + " (4D format)",
                       "Index: 12288*(chamber-1)+768*(roll-1)+384*(layer-1)+pad",
                       "chamber in [1,18], roll in [1,16], layer in [1,2], pad in [0,383]",
                       "Value: CSC 1/8-strip number"},
                      padEs4D);
      writeIndexedLUT("GEMCSCLUT_roll_min_wg_ME21_" + ecTag + "_4d.txt",
                      {"GEM roll to CSC min wiregroup LUT for ME21 " + ecLabel + " (4D format)",
                       "Index: 12288*(chamber-1)+768*(roll-1)+384*(layer-1)+pad",
                       "chamber in [1,18], roll in [1,16], layer in [1,2], pad in [0,383]",
                       "Value: CSC wiregroup"},
                      minWg4D);
      writeIndexedLUT("GEMCSCLUT_roll_max_wg_ME21_" + ecTag + "_4d.txt",
                      {"GEM roll to CSC max wiregroup LUT for ME21 " + ecLabel + " (4D format)",
                       "Index: 12288*(chamber-1)+768*(roll-1)+384*(layer-1)+pad",
                       "chamber in [1,18], roll in [1,16], layer in [1,2], pad in [0,383]",
                       "Value: CSC wiregroup"},
                      maxWg4D);
    }
  }
}

//define this as a plug-in
#include "FWCore/Framework/interface/MakerMacros.h"
DEFINE_FWK_MODULE(GEMCSCLUTAnalyzer);
