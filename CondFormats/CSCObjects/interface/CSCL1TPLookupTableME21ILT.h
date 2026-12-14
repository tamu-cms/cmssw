#ifndef CondFormats_CSCObjects_CSCL1TPLookupTableME21ILT_h
#define CondFormats_CSCObjects_CSCL1TPLookupTableME21ILT_h

#include "CSCL1TPLookupTableME11ILT.h"

class CSCL1TPLookupTableME21ILT {
public:
  using t_lut = CSCL1TPLookupTableUtils::t_lut;
  // ME21 layout: chamber in [1,18], roll in [1,16], layer in [1,2], pad in [0,383]
  using GEMLayout = CSCL1TPLookupTableUtils::GEMLayout<18, 16, 2, 384>;

  DECLARE_CSCL1TP_LUT(GEM_pad_CSC_es_ME21_even);
  DECLARE_CSCL1TP_LUT(GEM_pad_CSC_es_ME21_odd);
  DECLARE_CSCL1TP_LUT(GEM_roll_L1_CSC_min_wg_ME21_even);
  DECLARE_CSCL1TP_LUT(GEM_roll_L1_CSC_max_wg_ME21_even);
  DECLARE_CSCL1TP_LUT(GEM_roll_L1_CSC_min_wg_ME21_odd);
  DECLARE_CSCL1TP_LUT(GEM_roll_L1_CSC_max_wg_ME21_odd);
  DECLARE_CSCL1TP_LUT(GEM_roll_L2_CSC_min_wg_ME21_even);
  DECLARE_CSCL1TP_LUT(GEM_roll_L2_CSC_max_wg_ME21_even);
  DECLARE_CSCL1TP_LUT(GEM_roll_L2_CSC_min_wg_ME21_odd);
  DECLARE_CSCL1TP_LUT(GEM_roll_L2_CSC_max_wg_ME21_odd);
  DECLARE_CSCL1TP_LUT(es_diff_slope_L1_ME21_even);
  DECLARE_CSCL1TP_LUT(es_diff_slope_L1_ME21_odd);
  DECLARE_CSCL1TP_LUT(es_diff_slope_L2_ME21_even);
  DECLARE_CSCL1TP_LUT(es_diff_slope_L2_ME21_odd);
  DECLARE_CSCL1TP_LUT(CSC_slope_cosi_2to1_L1_ME21_even);
  DECLARE_CSCL1TP_LUT(CSC_slope_cosi_2to1_L1_ME21_odd);
  DECLARE_CSCL1TP_LUT(CSC_slope_cosi_3to1_L1_ME21_even);
  DECLARE_CSCL1TP_LUT(CSC_slope_cosi_3to1_L1_ME21_odd);
  DECLARE_CSCL1TP_LUT(CSC_slope_cosi_corr_L1_ME21_even);
  DECLARE_CSCL1TP_LUT(CSC_slope_cosi_corr_L1_ME21_odd);
  DECLARE_CSCL1TP_LUT(CSC_slope_corr_L1_ME21_even);
  DECLARE_CSCL1TP_LUT(CSC_slope_corr_L1_ME21_odd);
  DECLARE_CSCL1TP_LUT(CSC_slope_corr_L2_ME21_even);
  DECLARE_CSCL1TP_LUT(CSC_slope_corr_L2_ME21_odd);

  unsigned es_diff_slope_bit_width() const;

  // GEM alignment corrections in 1/8-strip units.
  // 2D format: chamber x roll.
  // 3D format: chamber x roll x layer.
  // 4D format: chamber x roll x layer x pad.
  // Format is detected automatically from LUT size.
  void set_GEM_align_corr_es_ME21_positive_endcap(std::vector<int> lut);
  void set_GEM_align_corr_es_ME21_negative_endcap(std::vector<int> lut);
  int GEM_align_corr_es_ME21_positive_endcap(unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;
  int GEM_align_corr_es_ME21_negative_endcap(unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;

  // Optional per-endcap GEM-CSC coordinate conversion LUTs.
  // pad -> es supports 2D (chamber x pad), 3D (chamber x layer x pad),
  // 3D (chamber x roll x pad), or 4D (chamber x roll x layer x pad).
  // roll -> min/max wg supports 2D (chamber x roll), 3D (chamber x roll x layer),
  // or 4D (chamber x roll x layer x pad).
  // Unified accessors fall back to legacy 1D even/odd (and L1/L2) tables when per-endcap LUTs are not set.
  void set_GEM_pad_CSC_es_ME21_positive_endcap(t_lut lut);
  void set_GEM_pad_CSC_es_ME21_negative_endcap(t_lut lut);
  unsigned GEM_pad_CSC_es_ME21_positive_endcap(unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;
  unsigned GEM_pad_CSC_es_ME21_negative_endcap(unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;
  unsigned GEM_pad_CSC_es_ME21(
      bool isPositiveEndcap, unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;

  void set_GEM_roll_CSC_min_wg_ME21_positive_endcap(t_lut lut);
  void set_GEM_roll_CSC_min_wg_ME21_negative_endcap(t_lut lut);
  unsigned GEM_roll_CSC_min_wg_ME21_positive_endcap(unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;
  unsigned GEM_roll_CSC_min_wg_ME21_negative_endcap(unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;
  unsigned GEM_roll_CSC_min_wg_ME21(
      bool isPositiveEndcap, unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;

  void set_GEM_roll_CSC_max_wg_ME21_positive_endcap(t_lut lut);
  void set_GEM_roll_CSC_max_wg_ME21_negative_endcap(t_lut lut);
  unsigned GEM_roll_CSC_max_wg_ME21_positive_endcap(unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;
  unsigned GEM_roll_CSC_max_wg_ME21_negative_endcap(unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;
  unsigned GEM_roll_CSC_max_wg_ME21(
      bool isPositiveEndcap, unsigned chamber, unsigned roll, unsigned layer, unsigned pad) const;

  COND_SERIALIZABLE;

private:
  std::vector<int> GEM_align_corr_es_ME21_positive_endcap_;
  std::vector<int> GEM_align_corr_es_ME21_negative_endcap_;

  t_lut GEM_pad_CSC_es_ME21_positive_endcap_;
  t_lut GEM_pad_CSC_es_ME21_negative_endcap_;
  t_lut GEM_roll_CSC_min_wg_ME21_positive_endcap_;
  t_lut GEM_roll_CSC_min_wg_ME21_negative_endcap_;
  t_lut GEM_roll_CSC_max_wg_ME21_positive_endcap_;
  t_lut GEM_roll_CSC_max_wg_ME21_negative_endcap_;
};

#endif
