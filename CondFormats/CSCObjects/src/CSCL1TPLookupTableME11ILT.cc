#include "CondFormats/CSCObjects/interface/CSCL1TPLookupTableME11ILT.h"
#include "FWCore/Utilities/interface/Exception.h"
#include <algorithm>

unsigned CSCL1TPLookupTableUtils::get_lut_bit_width(const std::vector<unsigned>& lut) {
  const auto iter = std::max_element(lut.begin(), lut.end());
  return iter == lut.end() || *iter == 0 ? 0 : std::bit_width(*iter);
}

unsigned CSCL1TPLookupTableUtils::get_common_lut_bit_width(std::initializer_list<unsigned> luts_bit_width,
                                                           std::string_view lut_group_name) {
  const auto min_max = std::minmax(luts_bit_width);
  if (min_max.first != min_max.second)
    throw cms::Exception("InvalidLookupTable")
        << "Inconsistent bit widths among " << lut_group_name << " LUTs: " << min_max.first << " vs " << min_max.second;
  return min_max.first;
}

#define DEFINE_LUT(NAME) DEFINE_CSCL1TP_LUT(CSCL1TPLookupTableME11ILT, NAME)

DEFINE_LUT(GEM_pad_CSC_es_ME11b_even);
DEFINE_LUT(GEM_pad_CSC_es_ME11a_even);
DEFINE_LUT(GEM_pad_CSC_es_ME11b_odd);
DEFINE_LUT(GEM_pad_CSC_es_ME11a_odd);

DEFINE_LUT(GEM_roll_CSC_min_wg_ME11_even);
DEFINE_LUT(GEM_roll_CSC_max_wg_ME11_even);
DEFINE_LUT(GEM_roll_CSC_min_wg_ME11_odd);
DEFINE_LUT(GEM_roll_CSC_max_wg_ME11_odd);

DEFINE_LUT(CSC_slope_cosi_2to1_L1_ME11a_even);
DEFINE_LUT(CSC_slope_cosi_2to1_L1_ME11a_odd);
DEFINE_LUT(CSC_slope_cosi_3to1_L1_ME11a_even);
DEFINE_LUT(CSC_slope_cosi_3to1_L1_ME11a_odd);

DEFINE_LUT(CSC_slope_cosi_2to1_L1_ME11b_even);
DEFINE_LUT(CSC_slope_cosi_2to1_L1_ME11b_odd);
DEFINE_LUT(CSC_slope_cosi_3to1_L1_ME11b_even);
DEFINE_LUT(CSC_slope_cosi_3to1_L1_ME11b_odd);

DEFINE_LUT(CSC_slope_cosi_corr_L1_ME11a_even);
DEFINE_LUT(CSC_slope_cosi_corr_L1_ME11b_even);
DEFINE_LUT(CSC_slope_cosi_corr_L1_ME11a_odd);
DEFINE_LUT(CSC_slope_cosi_corr_L1_ME11b_odd);

DEFINE_LUT(CSC_slope_corr_L1_ME11a_even);
DEFINE_LUT(CSC_slope_corr_L1_ME11b_even);
DEFINE_LUT(CSC_slope_corr_L1_ME11a_odd);
DEFINE_LUT(CSC_slope_corr_L1_ME11b_odd);
DEFINE_LUT(CSC_slope_corr_L2_ME11a_even);
DEFINE_LUT(CSC_slope_corr_L2_ME11b_even);
DEFINE_LUT(CSC_slope_corr_L2_ME11a_odd);
DEFINE_LUT(CSC_slope_corr_L2_ME11b_odd);

DEFINE_LUT(es_diff_slope_L1_ME11a_even);
DEFINE_LUT(es_diff_slope_L1_ME11a_odd);
DEFINE_LUT(es_diff_slope_L1_ME11b_even);
DEFINE_LUT(es_diff_slope_L1_ME11b_odd);
DEFINE_LUT(es_diff_slope_L2_ME11a_even);
DEFINE_LUT(es_diff_slope_L2_ME11a_odd);
DEFINE_LUT(es_diff_slope_L2_ME11b_even);
DEFINE_LUT(es_diff_slope_L2_ME11b_odd);

void CSCL1TPLookupTableME11ILT::set_GEM_align_corr_es_ME11_positive_endcap(std::vector<int> lut) {
  GEMLayout::checkLUTSize(lut.size(), "GEM_align_corr_es_ME11_positive_endcap");
  GEM_align_corr_es_ME11_positive_endcap_ = std::move(lut);
}
void CSCL1TPLookupTableME11ILT::set_GEM_align_corr_es_ME11_negative_endcap(std::vector<int> lut) {
  GEMLayout::checkLUTSize(lut.size(), "GEM_align_corr_es_ME11_negative_endcap");
  GEM_align_corr_es_ME11_negative_endcap_ = std::move(lut);
}

int CSCL1TPLookupTableME11ILT::GEM_align_corr_es_ME11_positive_endcap(unsigned chamber,
                                                                      unsigned roll,
                                                                      unsigned layer,
                                                                      unsigned pad) const {
  const unsigned idx = GEMLayout::getIdx(GEM_align_corr_es_ME11_positive_endcap_.size(), chamber, roll, layer, pad);
  return GEM_align_corr_es_ME11_positive_endcap_.at(idx);
}
int CSCL1TPLookupTableME11ILT::GEM_align_corr_es_ME11_negative_endcap(unsigned chamber,
                                                                      unsigned roll,
                                                                      unsigned layer,
                                                                      unsigned pad) const {
  const unsigned idx = GEMLayout::getIdx(GEM_align_corr_es_ME11_negative_endcap_.size(), chamber, roll, layer, pad);
  return GEM_align_corr_es_ME11_negative_endcap_.at(idx);
}

void CSCL1TPLookupTableME11ILT::set_GEM_pad_CSC_es_ME11a_positive_endcap(t_lut lut) {
  GEMLayout::checkPadLUTSize(lut.size(), "GEM_pad_CSC_es_ME11a_positive_endcap");
  GEM_pad_CSC_es_ME11a_positive_endcap_ = std::move(lut);
}
void CSCL1TPLookupTableME11ILT::set_GEM_pad_CSC_es_ME11a_negative_endcap(t_lut lut) {
  GEMLayout::checkPadLUTSize(lut.size(), "GEM_pad_CSC_es_ME11a_negative_endcap");
  GEM_pad_CSC_es_ME11a_negative_endcap_ = std::move(lut);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_pad_CSC_es_ME11a_positive_endcap(unsigned chamber,
                                                                         unsigned roll,
                                                                         unsigned layer,
                                                                         unsigned pad) const {
  const unsigned idx = GEMLayout::getIdxPad(GEM_pad_CSC_es_ME11a_positive_endcap_.size(), chamber, roll, layer, pad);
  return GEM_pad_CSC_es_ME11a_positive_endcap_.at(idx);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_pad_CSC_es_ME11a_negative_endcap(unsigned chamber,
                                                                         unsigned roll,
                                                                         unsigned layer,
                                                                         unsigned pad) const {
  const unsigned idx = GEMLayout::getIdxPad(GEM_pad_CSC_es_ME11a_negative_endcap_.size(), chamber, roll, layer, pad);
  return GEM_pad_CSC_es_ME11a_negative_endcap_.at(idx);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_pad_CSC_es_ME11a(
    bool isPositiveEndcap, unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const {
  if (GEM_pad_CSC_es_ME11a_positive_endcap_.empty() != GEM_pad_CSC_es_ME11a_negative_endcap_.empty()) {
    throw cms::Exception("InvalidLookupTable") << "Only one endcap LUT is loaded for GEM_pad_CSC_es_ME11a";
  }
  if (!GEM_pad_CSC_es_ME11a_positive_endcap_.empty()) {
    return isPositiveEndcap ? GEM_pad_CSC_es_ME11a_positive_endcap(chamber, roll, layer, pad)
                            : GEM_pad_CSC_es_ME11a_negative_endcap(chamber, roll, layer, pad);
  }
  GEMLayout::checkIndices(chamber, roll, layer, pad);
  return (chamber % 2 == 0) ? GEM_pad_CSC_es_ME11a_even(pad) : GEM_pad_CSC_es_ME11a_odd(pad);
}

void CSCL1TPLookupTableME11ILT::set_GEM_pad_CSC_es_ME11b_positive_endcap(t_lut lut) {
  GEMLayout::checkPadLUTSize(lut.size(), "GEM_pad_CSC_es_ME11b_positive_endcap");
  GEM_pad_CSC_es_ME11b_positive_endcap_ = std::move(lut);
}
void CSCL1TPLookupTableME11ILT::set_GEM_pad_CSC_es_ME11b_negative_endcap(t_lut lut) {
  GEMLayout::checkPadLUTSize(lut.size(), "GEM_pad_CSC_es_ME11b_negative_endcap");
  GEM_pad_CSC_es_ME11b_negative_endcap_ = std::move(lut);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_pad_CSC_es_ME11b_positive_endcap(unsigned chamber,
                                                                         unsigned roll,
                                                                         unsigned layer,
                                                                         unsigned pad) const {
  const unsigned idx = GEMLayout::getIdxPad(GEM_pad_CSC_es_ME11b_positive_endcap_.size(), chamber, roll, layer, pad);
  return GEM_pad_CSC_es_ME11b_positive_endcap_.at(idx);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_pad_CSC_es_ME11b_negative_endcap(unsigned chamber,
                                                                         unsigned roll,
                                                                         unsigned layer,
                                                                         unsigned pad) const {
  const unsigned idx = GEMLayout::getIdxPad(GEM_pad_CSC_es_ME11b_negative_endcap_.size(), chamber, roll, layer, pad);
  return GEM_pad_CSC_es_ME11b_negative_endcap_.at(idx);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_pad_CSC_es_ME11b(
    bool isPositiveEndcap, unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const {
  if (GEM_pad_CSC_es_ME11b_positive_endcap_.empty() != GEM_pad_CSC_es_ME11b_negative_endcap_.empty()) {
    throw cms::Exception("InvalidLookupTable") << "Only one endcap LUT is loaded for GEM_pad_CSC_es_ME11b";
  }
  if (!GEM_pad_CSC_es_ME11b_positive_endcap_.empty()) {
    return isPositiveEndcap ? GEM_pad_CSC_es_ME11b_positive_endcap(chamber, roll, layer, pad)
                            : GEM_pad_CSC_es_ME11b_negative_endcap(chamber, roll, layer, pad);
  }
  GEMLayout::checkIndices(chamber, roll, layer, pad);
  return (chamber % 2 == 0) ? GEM_pad_CSC_es_ME11b_even(pad) : GEM_pad_CSC_es_ME11b_odd(pad);
}

void CSCL1TPLookupTableME11ILT::set_GEM_roll_CSC_min_wg_ME11_positive_endcap(t_lut lut) {
  GEMLayout::checkLUTSize(lut.size(), "GEM_roll_CSC_min_wg_ME11_positive_endcap");
  GEM_roll_CSC_min_wg_ME11_positive_endcap_ = std::move(lut);
}
void CSCL1TPLookupTableME11ILT::set_GEM_roll_CSC_min_wg_ME11_negative_endcap(t_lut lut) {
  GEMLayout::checkLUTSize(lut.size(), "GEM_roll_CSC_min_wg_ME11_negative_endcap");
  GEM_roll_CSC_min_wg_ME11_negative_endcap_ = std::move(lut);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_roll_CSC_min_wg_ME11_positive_endcap(unsigned chamber,
                                                                             unsigned roll,
                                                                             unsigned layer,
                                                                             unsigned pad) const {
  const unsigned idx = GEMLayout::getIdx(GEM_roll_CSC_min_wg_ME11_positive_endcap_.size(), chamber, roll, layer, pad);
  return GEM_roll_CSC_min_wg_ME11_positive_endcap_.at(idx);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_roll_CSC_min_wg_ME11_negative_endcap(unsigned chamber,
                                                                             unsigned roll,
                                                                             unsigned layer,
                                                                             unsigned pad) const {
  const unsigned idx = GEMLayout::getIdx(GEM_roll_CSC_min_wg_ME11_negative_endcap_.size(), chamber, roll, layer, pad);
  return GEM_roll_CSC_min_wg_ME11_negative_endcap_.at(idx);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_roll_CSC_min_wg_ME11(
    bool isPositiveEndcap, unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const {
  if (GEM_roll_CSC_min_wg_ME11_positive_endcap_.empty() != GEM_roll_CSC_min_wg_ME11_negative_endcap_.empty()) {
    throw cms::Exception("InvalidLookupTable") << "Only one endcap LUT is loaded for GEM_roll_CSC_min_wg_ME11";
  }
  if (!GEM_roll_CSC_min_wg_ME11_positive_endcap_.empty()) {
    return isPositiveEndcap ? GEM_roll_CSC_min_wg_ME11_positive_endcap(chamber, roll, layer, pad)
                            : GEM_roll_CSC_min_wg_ME11_negative_endcap(chamber, roll, layer, pad);
  }
  GEMLayout::checkIndices(chamber, roll, layer, pad);
  return (chamber % 2 == 0) ? GEM_roll_CSC_min_wg_ME11_even(roll - 1) : GEM_roll_CSC_min_wg_ME11_odd(roll - 1);
}

void CSCL1TPLookupTableME11ILT::set_GEM_roll_CSC_max_wg_ME11_positive_endcap(t_lut lut) {
  GEMLayout::checkLUTSize(lut.size(), "GEM_roll_CSC_max_wg_ME11_positive_endcap");
  GEM_roll_CSC_max_wg_ME11_positive_endcap_ = std::move(lut);
}
void CSCL1TPLookupTableME11ILT::set_GEM_roll_CSC_max_wg_ME11_negative_endcap(t_lut lut) {
  GEMLayout::checkLUTSize(lut.size(), "GEM_roll_CSC_max_wg_ME11_negative_endcap");
  GEM_roll_CSC_max_wg_ME11_negative_endcap_ = std::move(lut);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_roll_CSC_max_wg_ME11_positive_endcap(unsigned chamber,
                                                                             unsigned roll,
                                                                             unsigned layer,
                                                                             unsigned pad) const {
  const unsigned idx = GEMLayout::getIdx(GEM_roll_CSC_max_wg_ME11_positive_endcap_.size(), chamber, roll, layer, pad);
  return GEM_roll_CSC_max_wg_ME11_positive_endcap_.at(idx);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_roll_CSC_max_wg_ME11_negative_endcap(unsigned chamber,
                                                                             unsigned roll,
                                                                             unsigned layer,
                                                                             unsigned pad) const {
  const unsigned idx = GEMLayout::getIdx(GEM_roll_CSC_max_wg_ME11_negative_endcap_.size(), chamber, roll, layer, pad);
  return GEM_roll_CSC_max_wg_ME11_negative_endcap_.at(idx);
}
unsigned CSCL1TPLookupTableME11ILT::GEM_roll_CSC_max_wg_ME11(
    bool isPositiveEndcap, unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const {
  if (GEM_roll_CSC_max_wg_ME11_positive_endcap_.empty() != GEM_roll_CSC_max_wg_ME11_negative_endcap_.empty()) {
    throw cms::Exception("InvalidLookupTable") << "Only one endcap LUT is loaded for GEM_roll_CSC_max_wg_ME11";
  }
  if (!GEM_roll_CSC_max_wg_ME11_positive_endcap_.empty()) {
    return isPositiveEndcap ? GEM_roll_CSC_max_wg_ME11_positive_endcap(chamber, roll, layer, pad)
                            : GEM_roll_CSC_max_wg_ME11_negative_endcap(chamber, roll, layer, pad);
  }
  GEMLayout::checkIndices(chamber, roll, layer, pad);
  return (chamber % 2 == 0) ? GEM_roll_CSC_max_wg_ME11_even(roll - 1) : GEM_roll_CSC_max_wg_ME11_odd(roll - 1);
}

unsigned CSCL1TPLookupTableME11ILT::es_diff_slope_bit_width() const {
  return CSCL1TPLookupTableUtils::get_common_lut_bit_width(
      {
          es_diff_slope_L1_ME11a_even_bit_width(),
          es_diff_slope_L1_ME11a_odd_bit_width(),
          es_diff_slope_L1_ME11b_even_bit_width(),
          es_diff_slope_L1_ME11b_odd_bit_width(),
          es_diff_slope_L2_ME11a_even_bit_width(),
          es_diff_slope_L2_ME11a_odd_bit_width(),
          es_diff_slope_L2_ME11b_even_bit_width(),
          es_diff_slope_L2_ME11b_odd_bit_width(),
      },
      "es_diff_slope");
}

#undef DEFINE_LUT
