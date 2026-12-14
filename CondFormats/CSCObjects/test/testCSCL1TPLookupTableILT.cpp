#include "CondFormats/CSCObjects/interface/CSCL1TPLookupTableME11ILT.h"
#include "CondFormats/CSCObjects/interface/CSCL1TPLookupTableME21ILT.h"

#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>

namespace {

  template <typename Fn>
  void expectInvalidLUT(Fn&& fn, const char* label) {
    bool threw = false;
    try {
      fn();
    } catch (const cms::Exception& e) {
      threw = (e.category() == "InvalidLookupTable");
    }
    if (!threw) {
      std::cerr << "Expected cms::Exception(\"InvalidLookupTable\") for: " << label << std::endl;
      std::abort();
    }
  }

  std::vector<unsigned> iotaVec(size_t n, unsigned offset = 0) {
    std::vector<unsigned> v(n);
    std::iota(v.begin(), v.end(), offset);
    return v;
  }

  std::vector<int> signedIotaVec(size_t n, int offset = 0) {
    std::vector<int> v(n);
    std::iota(v.begin(), v.end(), offset);
    return v;
  }

  void testME11() {
    using L = CSCL1TPLookupTableME11ILT::GEMLayout;
    static_assert(L::size2D == 288);
    static_assert(L::size3D == 576);
    static_assert(L::size4D == 110592);
    static_assert(L::size2DPad == 6912);
    static_assert(L::size3DLayerPad == 13824);
    static_assert(L::size3DRollPad == 55296);

    CSCL1TPLookupTableME11ILT lut;
    lut.set_GEM_pad_CSC_es_ME11a_even(iotaVec(L::nPads, 1000));
    lut.set_GEM_pad_CSC_es_ME11a_odd(iotaVec(L::nPads, 2000));
    lut.set_GEM_pad_CSC_es_ME11b_even(iotaVec(L::nPads, 3000));
    lut.set_GEM_pad_CSC_es_ME11b_odd(iotaVec(L::nPads, 4000));
    lut.set_GEM_roll_CSC_min_wg_ME11_even(iotaVec(L::nRolls, 10));
    lut.set_GEM_roll_CSC_min_wg_ME11_odd(iotaVec(L::nRolls, 20));
    lut.set_GEM_roll_CSC_max_wg_ME11_even(iotaVec(L::nRolls, 30));
    lut.set_GEM_roll_CSC_max_wg_ME11_odd(iotaVec(L::nRolls, 40));

    // Legacy 1D fallbacks
    assert(lut.GEM_pad_CSC_es_ME11a(true, 2, 8, 1, 5) == 1005);
    assert(lut.GEM_pad_CSC_es_ME11a(false, 3, 8, 2, 5) == 2005);
    assert(lut.GEM_pad_CSC_es_ME11b(true, 4, 3, 1, 10) == 3010);
    assert(lut.GEM_pad_CSC_es_ME11b(false, 5, 3, 2, 10) == 4010);
    assert(lut.GEM_roll_CSC_min_wg_ME11(true, 2, 4, 1, 12) == 13);
    assert(lut.GEM_roll_CSC_min_wg_ME11(false, 3, 4, 2, 12) == 23);
    assert(lut.GEM_roll_CSC_max_wg_ME11(true, 2, 4, 2, 12) == 33);
    assert(lut.GEM_roll_CSC_max_wg_ME11(false, 3, 4, 1, 12) == 43);

    // Alignment 2D, 3D, 4D
    lut.set_GEM_align_corr_es_ME11_positive_endcap(signedIotaVec(L::size2D, -100));
    lut.set_GEM_align_corr_es_ME11_negative_endcap(signedIotaVec(L::size2D, 100));
    assert(lut.GEM_align_corr_es_ME11_positive_endcap(3, 5, 1, 0) == -100 + int(L::getIdx2D(3, 5)));
    assert(lut.GEM_align_corr_es_ME11_positive_endcap(3, 5, 2, 191) == -100 + int(L::getIdx2D(3, 5)));
    assert(lut.GEM_align_corr_es_ME11_negative_endcap(3, 5, 2, 191) == 100 + int(L::getIdx2D(3, 5)));

    lut.set_GEM_align_corr_es_ME11_positive_endcap(signedIotaVec(L::size3D, -200));
    lut.set_GEM_align_corr_es_ME11_negative_endcap(signedIotaVec(L::size3D, 200));
    assert(lut.GEM_align_corr_es_ME11_positive_endcap(3, 5, 1, 0) == -200 + int(L::getIdx3D(3, 5, 1)));
    assert(lut.GEM_align_corr_es_ME11_positive_endcap(3, 5, 2, 191) == -200 + int(L::getIdx3D(3, 5, 2)));
    assert(lut.GEM_align_corr_es_ME11_positive_endcap(3, 5, 1, 0) !=
           lut.GEM_align_corr_es_ME11_positive_endcap(3, 5, 2, 0));
    assert(lut.GEM_align_corr_es_ME11_negative_endcap(36, 8, 2, 0) == 200 + int(L::getIdx3D(36, 8, 2)));

    lut.set_GEM_align_corr_es_ME11_positive_endcap(signedIotaVec(L::size4D, -500));
    lut.set_GEM_align_corr_es_ME11_negative_endcap(signedIotaVec(L::size4D, 500));
    assert(lut.GEM_align_corr_es_ME11_positive_endcap(12, 6, 2, 77) == -500 + int(L::getIdx4D(12, 6, 2, 77)));
    assert(lut.GEM_align_corr_es_ME11_negative_endcap(12, 6, 2, 77) == 500 + int(L::getIdx4D(12, 6, 2, 77)));

    // Half-loaded endcap pair must throw on either endcap
    {
      CSCL1TPLookupTableME11ILT partial;
      partial.set_GEM_pad_CSC_es_ME11b_even(iotaVec(L::nPads));
      partial.set_GEM_pad_CSC_es_ME11b_odd(iotaVec(L::nPads));
      partial.set_GEM_pad_CSC_es_ME11b_positive_endcap(iotaVec(L::size2DPad));
      expectInvalidLUT([&] { (void)partial.GEM_pad_CSC_es_ME11b(true, 1, 1, 1, 0); }, "ME11b half-loaded pos");
      expectInvalidLUT([&] { (void)partial.GEM_pad_CSC_es_ME11b(false, 1, 1, 1, 0); }, "ME11b half-loaded neg");
    }

    // pad -> es: 2D (ch, pad), 3D (ch, layer, pad), 3D (ch, roll, pad), 4D (ch, roll, layer, pad)
    lut.set_GEM_pad_CSC_es_ME11b_positive_endcap(iotaVec(L::size2DPad, 10000));
    lut.set_GEM_pad_CSC_es_ME11b_negative_endcap(iotaVec(L::size2DPad, 20000));
    assert(lut.GEM_pad_CSC_es_ME11b(true, 7, 1, 1, 42) == 10000 + L::getIdx2DPad(7, 42));
    assert(lut.GEM_pad_CSC_es_ME11b(true, 7, 8, 2, 42) == 10000 + L::getIdx2DPad(7, 42));
    assert(lut.GEM_pad_CSC_es_ME11b(false, 7, 3, 2, 42) == 20000 + L::getIdx2DPad(7, 42));

    lut.set_GEM_pad_CSC_es_ME11b_positive_endcap(iotaVec(L::size3DLayerPad, 30000));
    lut.set_GEM_pad_CSC_es_ME11b_negative_endcap(iotaVec(L::size3DLayerPad, 50000));
    assert(lut.GEM_pad_CSC_es_ME11b(true, 7, 1, 1, 42) == 30000 + L::getIdx3DLayerPad(7, 1, 42));
    assert(lut.GEM_pad_CSC_es_ME11b(true, 7, 8, 2, 42) == 30000 + L::getIdx3DLayerPad(7, 2, 42));
    assert(lut.GEM_pad_CSC_es_ME11b(false, 7, 3, 2, 42) == 50000 + L::getIdx3DLayerPad(7, 2, 42));

    lut.set_GEM_pad_CSC_es_ME11b_positive_endcap(iotaVec(L::size3DRollPad, 100000));
    lut.set_GEM_pad_CSC_es_ME11b_negative_endcap(iotaVec(L::size3DRollPad, 200000));
    assert(lut.GEM_pad_CSC_es_ME11b(true, 7, 3, 1, 42) == 100000 + L::getIdx3DRollPad(7, 3, 42));
    assert(lut.GEM_pad_CSC_es_ME11b(true, 7, 3, 2, 42) == 100000 + L::getIdx3DRollPad(7, 3, 42));
    assert(lut.GEM_pad_CSC_es_ME11b(false, 7, 5, 2, 42) == 200000 + L::getIdx3DRollPad(7, 5, 42));

    lut.set_GEM_pad_CSC_es_ME11a_positive_endcap(iotaVec(L::size4D, 300000));
    lut.set_GEM_pad_CSC_es_ME11a_negative_endcap(iotaVec(L::size4D, 500000));
    assert(lut.GEM_pad_CSC_es_ME11a(true, 36, 8, 2, 191) == 300000 + L::getIdx4D(36, 8, 2, 191));
    assert(lut.GEM_pad_CSC_es_ME11a(false, 36, 8, 2, 191) == 500000 + L::getIdx4D(36, 8, 2, 191));

    // roll -> wg: 2D, 3D, 4D
    lut.set_GEM_roll_CSC_min_wg_ME11_positive_endcap(iotaVec(L::size2D, 1));
    lut.set_GEM_roll_CSC_min_wg_ME11_negative_endcap(iotaVec(L::size2D, 1000));
    assert(lut.GEM_roll_CSC_min_wg_ME11(true, 10, 4, 1, 0) == 1 + L::getIdx2D(10, 4));
    assert(lut.GEM_roll_CSC_min_wg_ME11(false, 10, 4, 2, 191) == 1000 + L::getIdx2D(10, 4));

    lut.set_GEM_roll_CSC_min_wg_ME11_positive_endcap(iotaVec(L::size3D, 2000));
    lut.set_GEM_roll_CSC_min_wg_ME11_negative_endcap(iotaVec(L::size3D, 4000));
    assert(lut.GEM_roll_CSC_min_wg_ME11(true, 10, 4, 1, 0) == 2000 + L::getIdx3D(10, 4, 1));
    assert(lut.GEM_roll_CSC_min_wg_ME11(true, 10, 4, 2, 191) == 2000 + L::getIdx3D(10, 4, 2));
    assert(lut.GEM_roll_CSC_min_wg_ME11(false, 10, 4, 2, 55) == 4000 + L::getIdx3D(10, 4, 2));

    lut.set_GEM_roll_CSC_max_wg_ME11_positive_endcap(iotaVec(L::size4D, 10));
    lut.set_GEM_roll_CSC_max_wg_ME11_negative_endcap(iotaVec(L::size4D, 200000));
    assert(lut.GEM_roll_CSC_max_wg_ME11(true, 2, 3, 2, 100) == 10 + L::getIdx4D(2, 3, 2, 100));
    assert(lut.GEM_roll_CSC_max_wg_ME11(false, 2, 3, 2, 100) == 200000 + L::getIdx4D(2, 3, 2, 100));

    // Invalid sizes and indices
    expectInvalidLUT([&] { lut.set_GEM_align_corr_es_ME11_positive_endcap(std::vector<int>(0)); }, "ME11 align size 0");
    expectInvalidLUT([&] { lut.set_GEM_align_corr_es_ME11_positive_endcap(std::vector<int>(575)); },
                     "ME11 align size 575");
    expectInvalidLUT([&] { lut.set_GEM_pad_CSC_es_ME11b_positive_endcap(iotaVec(192)); }, "ME11 pad size 192");
    expectInvalidLUT([&] { lut.set_GEM_pad_CSC_es_ME11b_positive_endcap(iotaVec(288)); }, "ME11 pad size 288");
    expectInvalidLUT([&] { lut.set_GEM_roll_CSC_min_wg_ME11_positive_endcap(iotaVec(8)); }, "ME11 wg size 8");
    expectInvalidLUT([&] { lut.set_GEM_roll_CSC_min_wg_ME11_positive_endcap(iotaVec(6912)); }, "ME11 wg size 6912");

    // Strong exception guarantee: previous valid LUT still intact after failed set
    assert(lut.GEM_roll_CSC_min_wg_ME11(true, 10, 4, 2, 191) == 2000 + L::getIdx3D(10, 4, 2));

    expectInvalidLUT([&] { (void)lut.GEM_pad_CSC_es_ME11a(true, 0, 1, 1, 0); }, "ME11 chamber 0");
    expectInvalidLUT([&] { (void)lut.GEM_pad_CSC_es_ME11a(true, 37, 1, 1, 0); }, "ME11 chamber 37");
    expectInvalidLUT([&] { (void)lut.GEM_pad_CSC_es_ME11a(true, 1, 0, 1, 0); }, "ME11 roll 0");
    expectInvalidLUT([&] { (void)lut.GEM_pad_CSC_es_ME11a(true, 1, 9, 1, 0); }, "ME11 roll 9");
    expectInvalidLUT([&] { (void)lut.GEM_pad_CSC_es_ME11a(true, 1, 1, 0, 0); }, "ME11 layer 0");
    expectInvalidLUT([&] { (void)lut.GEM_pad_CSC_es_ME11a(true, 1, 1, 3, 0); }, "ME11 layer 3");
    expectInvalidLUT([&] { (void)lut.GEM_pad_CSC_es_ME11a(true, 1, 1, 1, 192); }, "ME11 pad 192");
  }

  void testME21() {
    using L = CSCL1TPLookupTableME21ILT::GEMLayout;
    static_assert(L::size2D == 288);
    static_assert(L::size3D == 576);
    static_assert(L::size4D == 221184);
    static_assert(L::size2DPad == 6912);
    static_assert(L::size3DLayerPad == 13824);
    static_assert(L::size3DRollPad == 110592);

    CSCL1TPLookupTableME21ILT lut;
    lut.set_GEM_pad_CSC_es_ME21_even(iotaVec(L::nPads, 100));
    lut.set_GEM_pad_CSC_es_ME21_odd(iotaVec(L::nPads, 1000));
    lut.set_GEM_roll_L1_CSC_min_wg_ME21_even(iotaVec(L::nRolls, 10));
    lut.set_GEM_roll_L1_CSC_min_wg_ME21_odd(iotaVec(L::nRolls, 30));
    lut.set_GEM_roll_L2_CSC_min_wg_ME21_even(iotaVec(L::nRolls, 50));
    lut.set_GEM_roll_L2_CSC_min_wg_ME21_odd(iotaVec(L::nRolls, 70));
    lut.set_GEM_roll_L1_CSC_max_wg_ME21_even(iotaVec(L::nRolls, 110));
    lut.set_GEM_roll_L1_CSC_max_wg_ME21_odd(iotaVec(L::nRolls, 130));
    lut.set_GEM_roll_L2_CSC_max_wg_ME21_even(iotaVec(L::nRolls, 150));
    lut.set_GEM_roll_L2_CSC_max_wg_ME21_odd(iotaVec(L::nRolls, 170));

    // Legacy 1D fallbacks (including L1 vs L2 for ME21 roll->wg)
    assert(lut.GEM_pad_CSC_es_ME21(true, 2, 10, 1, 300) == 400);
    assert(lut.GEM_pad_CSC_es_ME21(false, 3, 10, 2, 300) == 1300);
    assert(lut.GEM_roll_CSC_min_wg_ME21(true, 2, 5, 1, 200) == 14);
    assert(lut.GEM_roll_CSC_min_wg_ME21(true, 2, 5, 2, 200) == 54);
    assert(lut.GEM_roll_CSC_min_wg_ME21(false, 3, 5, 1, 200) == 34);
    assert(lut.GEM_roll_CSC_min_wg_ME21(false, 3, 5, 2, 200) == 74);
    assert(lut.GEM_roll_CSC_max_wg_ME21(true, 2, 5, 1, 200) == 114);
    assert(lut.GEM_roll_CSC_max_wg_ME21(true, 2, 5, 2, 200) == 154);

    // Alignment 3D
    lut.set_GEM_align_corr_es_ME21_positive_endcap(signedIotaVec(L::size3D, -50));
    lut.set_GEM_align_corr_es_ME21_negative_endcap(signedIotaVec(L::size3D, 50));
    assert(lut.GEM_align_corr_es_ME21_positive_endcap(18, 16, 1, 383) == -50 + int(L::getIdx3D(18, 16, 1)));
    assert(lut.GEM_align_corr_es_ME21_negative_endcap(18, 16, 2, 383) == 50 + int(L::getIdx3D(18, 16, 2)));

    // pad -> es: 3D (ch, roll, pad) and 4D
    lut.set_GEM_pad_CSC_es_ME21_positive_endcap(iotaVec(L::size3DRollPad, 1));
    lut.set_GEM_pad_CSC_es_ME21_negative_endcap(iotaVec(L::size3DRollPad, 500000));
    assert(lut.GEM_pad_CSC_es_ME21(true, 18, 16, 1, 383) == 1 + L::getIdx3DRollPad(18, 16, 383));
    assert(lut.GEM_pad_CSC_es_ME21(false, 18, 16, 2, 383) == 500000 + L::getIdx3DRollPad(18, 16, 383));

    lut.set_GEM_pad_CSC_es_ME21_positive_endcap(iotaVec(L::size4D, 10));
    lut.set_GEM_pad_CSC_es_ME21_negative_endcap(iotaVec(L::size4D, 900000));
    assert(lut.GEM_pad_CSC_es_ME21(true, 18, 16, 2, 383) == 10 + L::getIdx4D(18, 16, 2, 383));
    assert(lut.GEM_pad_CSC_es_ME21(false, 18, 16, 1, 383) == 900000 + L::getIdx4D(18, 16, 1, 383));

    // roll -> wg: 3D and 4D
    lut.set_GEM_roll_CSC_min_wg_ME21_positive_endcap(iotaVec(L::size3D, 5));
    lut.set_GEM_roll_CSC_min_wg_ME21_negative_endcap(iotaVec(L::size3D, 1005));
    assert(lut.GEM_roll_CSC_min_wg_ME21(true, 9, 12, 1, 0) == 5 + L::getIdx3D(9, 12, 1));
    assert(lut.GEM_roll_CSC_min_wg_ME21(false, 9, 12, 2, 383) == 1005 + L::getIdx3D(9, 12, 2));

    lut.set_GEM_roll_CSC_max_wg_ME21_positive_endcap(iotaVec(L::size4D, 7));
    lut.set_GEM_roll_CSC_max_wg_ME21_negative_endcap(iotaVec(L::size4D, 300000));
    assert(lut.GEM_roll_CSC_max_wg_ME21(true, 9, 12, 2, 300) == 7 + L::getIdx4D(9, 12, 2, 300));
    assert(lut.GEM_roll_CSC_max_wg_ME21(false, 9, 12, 2, 300) == 300000 + L::getIdx4D(9, 12, 2, 300));

    expectInvalidLUT([&] { (void)lut.GEM_pad_CSC_es_ME21(true, 19, 1, 1, 0); }, "ME21 chamber 19");
    expectInvalidLUT([&] { (void)lut.GEM_pad_CSC_es_ME21(true, 1, 17, 1, 0); }, "ME21 roll 17");
    expectInvalidLUT([&] { (void)lut.GEM_pad_CSC_es_ME21(true, 1, 1, 1, 384); }, "ME21 pad 384");
  }

}  // namespace

int main() {
  testME11();
  testME21();
  return 0;
}
