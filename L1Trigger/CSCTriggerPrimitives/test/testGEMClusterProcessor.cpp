#include "L1Trigger/CSCTriggerPrimitives/interface/GEMClusterProcessor.h"
#include "CondFormats/CSCObjects/interface/CSCL1TPLookupTableME11ILT.h"
#include "CondFormats/CSCObjects/interface/CSCL1TPLookupTableME21ILT.h"
#include "DataFormats/GEMDigi/interface/GEMPadDigiClusterCollection.h"
#include "DataFormats/MuonDetId/interface/GEMDetId.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Utilities/interface/Exception.h"

#include <cassert>
#include <iostream>
#include <vector>

namespace {

  edm::ParameterSet makeConf(const std::string& padMode) {
    edm::ParameterSet conf;
    edm::ParameterSet common;
    conf.addParameter<edm::ParameterSet>("commonParam", common);

    edm::ParameterSet tmbPhase2;
    tmbPhase2.addParameter<unsigned int>("tmbL1aWindowSize", 7);
    conf.addParameter<edm::ParameterSet>("tmbPhase2", tmbPhase2);

    edm::ParameterSet tmbGem;
    tmbGem.addParameter<unsigned int>("delayGEMinOTMB", 0);
    tmbGem.addParameter<std::string>("gemRollToWgPadMode", padMode);
    conf.addParameter<edm::ParameterSet>("tmbPhase2GE11", tmbGem);
    conf.addParameter<edm::ParameterSet>("tmbPhase2GE21", tmbGem);

    edm::ParameterSet copad;
    copad.addParameter<unsigned int>("maxDeltaPad", 8);
    copad.addParameter<unsigned int>("maxDeltaRoll", 1);
    copad.addParameter<unsigned int>("maxDeltaBX", 0);
    conf.addParameter<edm::ParameterSet>("copadParamGE11", copad);
    conf.addParameter<edm::ParameterSet>("copadParamGE21", copad);

    return conf;
  }

  CSCL1TPLookupTableME11ILT makeBaseME11LUT() {
    using L = CSCL1TPLookupTableME11ILT::GEMLayout;
    CSCL1TPLookupTableME11ILT lut;
    std::vector<unsigned> padEven(L::nPads), padOdd(L::nPads);
    for (unsigned p = 0; p < L::nPads; ++p) {
      padEven[p] = 10 + p;
      padOdd[p] = 500 - p;
    }
    lut.set_GEM_pad_CSC_es_ME11b_even(padEven);
    lut.set_GEM_pad_CSC_es_ME11b_odd(padOdd);
    lut.set_GEM_pad_CSC_es_ME11a_even(padEven);
    lut.set_GEM_pad_CSC_es_ME11a_odd(padOdd);
    lut.set_GEM_roll_CSC_min_wg_ME11_even(std::vector<unsigned>(L::nRolls, 10));
    lut.set_GEM_roll_CSC_max_wg_ME11_even(std::vector<unsigned>(L::nRolls, 20));
    lut.set_GEM_roll_CSC_min_wg_ME11_odd(std::vector<unsigned>(L::nRolls, 15));
    lut.set_GEM_roll_CSC_max_wg_ME11_odd(std::vector<unsigned>(L::nRolls, 25));
    return lut;
  }

  void testInvalidPadMode() {
    bool threw = false;
    try {
      GEMClusterProcessor proc(1, 1, 2, makeConf("middle"));
    } catch (const cms::Exception& e) {
      threw = (e.category() == "InvalidConfiguration");
    }
    assert(threw);
  }

  void testME11RollToWgPadModesAndEndcaps() {
    using L = CSCL1TPLookupTableME11ILT::GEMLayout;
    auto lut = makeBaseME11LUT();

    // 4D pad->es and roll->wg where positive and negative endcaps differ and WG varies non-monotonically across pads
    std::vector<unsigned> posPad1b(L::size4D, 0), negPad1b(L::size4D, 0);
    std::vector<unsigned> posPad1a(L::size4D, 0), negPad1a(L::size4D, 0);
    std::vector<unsigned> posMinWg(L::size4D, 0), negMinWg(L::size4D, 0);
    std::vector<unsigned> posMaxWg(L::size4D, 0), negMaxWg(L::size4D, 0);

    const unsigned ch = 5;
    const unsigned roll = 3;
    // Cluster pads: 10, 11, 12 (first=10, middle=11, last=12) on layer 1 and layer 2
    for (unsigned layer : {1u, 2u}) {
      for (unsigned pad : {10u, 11u, 12u}) {
        const unsigned idx = L::getIdx4D(ch, roll, layer, pad);
        posPad1b[idx] = 100 * layer + pad;
        negPad1b[idx] = 300 * layer + pad;
        posPad1a[idx] = 520 + 10 * layer + pad;
        negPad1a[idx] = 620 + 10 * layer + pad;
      }
      // Layer- and endcap-specific WG profile across pads 10, 11, 12:
      // pad 10: min=12+L, max=22+L
      // pad 11: min=8+L,  max=30+L  (interior extremum tests true envelope!)
      // pad 12: min=14+L, max=26+L
      posMinWg[L::getIdx4D(ch, roll, layer, 10)] = 12 + layer;
      posMaxWg[L::getIdx4D(ch, roll, layer, 10)] = 22 + layer;
      posMinWg[L::getIdx4D(ch, roll, layer, 11)] = 8 + layer;
      posMaxWg[L::getIdx4D(ch, roll, layer, 11)] = 30 + layer;
      posMinWg[L::getIdx4D(ch, roll, layer, 12)] = 14 + layer;
      posMaxWg[L::getIdx4D(ch, roll, layer, 12)] = 26 + layer;

      negMinWg[L::getIdx4D(ch, roll, layer, 10)] = 20 + layer;
      negMaxWg[L::getIdx4D(ch, roll, layer, 10)] = 32 + layer;
      negMinWg[L::getIdx4D(ch, roll, layer, 11)] = 18 + layer;
      negMaxWg[L::getIdx4D(ch, roll, layer, 11)] = 40 + layer;
      negMinWg[L::getIdx4D(ch, roll, layer, 12)] = 24 + layer;
      negMaxWg[L::getIdx4D(ch, roll, layer, 12)] = 36 + layer;
    }

    lut.set_GEM_pad_CSC_es_ME11b_positive_endcap(posPad1b);
    lut.set_GEM_pad_CSC_es_ME11b_negative_endcap(negPad1b);
    lut.set_GEM_pad_CSC_es_ME11a_positive_endcap(posPad1a);
    lut.set_GEM_pad_CSC_es_ME11a_negative_endcap(negPad1a);
    lut.set_GEM_roll_CSC_min_wg_ME11_positive_endcap(posMinWg);
    lut.set_GEM_roll_CSC_min_wg_ME11_negative_endcap(negMinWg);
    lut.set_GEM_roll_CSC_max_wg_ME11_positive_endcap(posMaxWg);
    lut.set_GEM_roll_CSC_max_wg_ME11_negative_endcap(negMaxWg);

    auto runMode = [&](int region, const std::string& mode) {
      GEMPadDigiClusterCollection col;
      GEMDetId id1(region, 1, 1, 1, ch, roll);
      GEMDetId id2(region, 1, 1, 2, ch, roll);
      GEMPadDigiCluster cl1({10, 11, 12}, 0, GEMSubDetId::Station::GE11, 8);
      GEMPadDigiCluster cl2({10, 11, 12}, 0, GEMSubDetId::Station::GE11, 8);
      col.insertDigi(id1, cl1);
      col.insertDigi(id2, cl2);

      GEMClusterProcessor proc(region, 1, ch, makeConf(mode));
      proc.run(&col, &lut, nullptr);
      auto out = proc.getClusters(8, GEMClusterProcessor::CoincidenceClusters);
      assert(out.size() == 1);
      return out[0];
    };

    // Positive endcap
    {
      auto env = runMode(1, "envelope");
      assert(env.layer1_first_es() == 110 && env.layer1_last_es() == 112);
      assert(env.layer2_first_es() == 210 && env.layer2_last_es() == 212);
      assert(env.layer1_first_es_me1a() == 540 && env.layer1_last_es_me1a() == 542);
      assert(env.layer2_first_es_me1a() == 550 && env.layer2_last_es_me1a() == 552);
      assert(env.layer1_min_wg() == 9 && env.layer1_max_wg() == 31);
      assert(env.layer2_min_wg() == 10 && env.layer2_max_wg() == 32);

      auto first = runMode(1, "first");
      assert(first.layer1_min_wg() == 13 && first.layer1_max_wg() == 23);
      assert(first.layer2_min_wg() == 14 && first.layer2_max_wg() == 24);

      auto last = runMode(1, "last");
      assert(last.layer1_min_wg() == 15 && last.layer1_max_wg() == 27);
      assert(last.layer2_min_wg() == 16 && last.layer2_max_wg() == 28);
    }

    // Negative endcap (must pick negative tables!)
    {
      auto env = runMode(-1, "envelope");
      assert(env.layer1_first_es() == 310 && env.layer1_last_es() == 312);
      assert(env.layer2_first_es() == 610 && env.layer2_last_es() == 612);
      assert(env.layer1_min_wg() == 19 && env.layer1_max_wg() == 41);
      assert(env.layer2_min_wg() == 20 && env.layer2_max_wg() == 42);

      auto first = runMode(-1, "first");
      assert(first.layer1_min_wg() == 21 && first.layer1_max_wg() == 33);

      auto last = runMode(-1, "last");
      assert(last.layer2_min_wg() == 26 && last.layer2_max_wg() == 38);
    }

    // Single layer-1 cluster: layer2_min_wg / layer2_max_wg must stay unset (-1), never read uninitialized layer2_pad_
    {
      GEMPadDigiClusterCollection col;
      GEMDetId id1(1, 1, 1, 1, ch, roll);
      GEMPadDigiCluster cl1({10, 11, 12}, 0, GEMSubDetId::Station::GE11, 8);
      col.insertDigi(id1, cl1);
      GEMClusterProcessor proc(1, 1, ch, makeConf("envelope"));
      proc.run(&col, &lut, nullptr);
      auto out = proc.getClusters(8, GEMClusterProcessor::SingleClusters);
      assert(out.size() == 1);
      assert(out[0].layer1_min_wg() == 9 && out[0].layer1_max_wg() == 31);
      assert(out[0].layer2_min_wg() == -1 && out[0].layer2_max_wg() == -1);
    }
  }

  void testME21HighPadsAndEndcaps() {
    using L = CSCL1TPLookupTableME21ILT::GEMLayout;
    CSCL1TPLookupTableME21ILT lut;
    std::vector<unsigned> posPad(L::size4D, 0), negPad(L::size4D, 0);
    std::vector<unsigned> posMin(L::size4D, 0), negMin(L::size4D, 0);
    std::vector<unsigned> posMax(L::size4D, 0), negMax(L::size4D, 0);

    const unsigned ch = 12;
    const unsigned roll = 14;
    // Pads > 191 (exercises GE2/1 full 384-pad range!)
    for (unsigned pad : {300u, 301u}) {
      const unsigned idx = L::getIdx4D(ch, roll, 1, pad);
      posPad[idx] = 200 + (pad - 300);
      negPad[idx] = 400 + (pad - 300);
      posMin[idx] = 50 + (pad - 300);
      posMax[idx] = 60 + (pad - 300);
      negMin[idx] = 70 + (pad - 300);
      negMax[idx] = 80 + (pad - 300);
    }
    lut.set_GEM_pad_CSC_es_ME21_positive_endcap(posPad);
    lut.set_GEM_pad_CSC_es_ME21_negative_endcap(negPad);
    lut.set_GEM_roll_CSC_min_wg_ME21_positive_endcap(posMin);
    lut.set_GEM_roll_CSC_min_wg_ME21_negative_endcap(negMin);
    lut.set_GEM_roll_CSC_max_wg_ME21_positive_endcap(posMax);
    lut.set_GEM_roll_CSC_max_wg_ME21_negative_endcap(negMax);

    for (int region : {1, -1}) {
      GEMPadDigiClusterCollection col;
      GEMDetId id(region, 1, 2, 1, ch, roll);
      GEMPadDigiCluster cl({300, 301}, 0, GEMSubDetId::Station::GE21, 16);
      col.insertDigi(id, cl);

      GEMClusterProcessor proc(region, 2, ch, makeConf("envelope"));
      proc.run(&col, nullptr, &lut);
      auto out = proc.getClusters(8, GEMClusterProcessor::SingleClusters);
      assert(out.size() == 1);
      if (region == 1) {
        assert(out[0].layer1_first_es() == 200 && out[0].layer1_last_es() == 201);
        assert(out[0].layer1_min_wg() == 50 && out[0].layer1_max_wg() == 61);
      } else {
        assert(out[0].layer1_first_es() == 400 && out[0].layer1_last_es() == 401);
        assert(out[0].layer1_min_wg() == 70 && out[0].layer1_max_wg() == 81);
      }
    }
  }

}  // namespace

int main() {
  testInvalidPadMode();
  testME11RollToWgPadModesAndEndcaps();
  testME21HighPadsAndEndcaps();
  return 0;
}
