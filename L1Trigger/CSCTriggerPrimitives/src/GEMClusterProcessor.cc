#include "L1Trigger/CSCTriggerPrimitives/interface/GEMClusterProcessor.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/Utilities/interface/Exception.h"

#include <algorithm>
#include <iostream>
#include <string>

namespace {
  GEMClusterProcessor::RollToWgPadMode parseRollToWgPadMode(const std::string& mode) {
    if (mode == "envelope")
      return GEMClusterProcessor::RollToWgPadMode::Envelope;
    if (mode == "first")
      return GEMClusterProcessor::RollToWgPadMode::First;
    if (mode == "last")
      return GEMClusterProcessor::RollToWgPadMode::Last;
    throw cms::Exception("InvalidConfiguration")
        << "Unsupported gemRollToWgPadMode: '" << mode << "'. Expected 'envelope', 'first', or 'last'.";
  }
}  // namespace

GEMClusterProcessor::GEMClusterProcessor(int region, unsigned station, unsigned chamber, const edm::ParameterSet& conf)
    : region_(region), station_(station), chamber_(chamber), hasGE21Geometry16Partitions_(false) {
  isEven_ = chamber_ % 2 == 0;

  const edm::ParameterSet aux(conf.getParameter<edm::ParameterSet>("commonParam"));

  if (station_ == 1) {
    const edm::ParameterSet tmb(conf.getParameter<edm::ParameterSet>("tmbPhase2"));
    const edm::ParameterSet tmb_gem(conf.getParameter<edm::ParameterSet>("tmbPhase2GE11"));
    const edm::ParameterSet copad(conf.getParameter<edm::ParameterSet>("copadParamGE11"));
    tmbL1aWindowSize_ = tmb.getParameter<unsigned int>("tmbL1aWindowSize");
    delayGEMinOTMB_ = tmb_gem.getParameter<unsigned int>("delayGEMinOTMB");
    rollToWgPadMode_ = parseRollToWgPadMode(tmb_gem.getParameter<std::string>("gemRollToWgPadMode"));
    maxDeltaPad_ = copad.getParameter<unsigned int>("maxDeltaPad");
    maxDeltaRoll_ = copad.getParameter<unsigned int>("maxDeltaRoll");
    maxDeltaBX_ = copad.getParameter<unsigned int>("maxDeltaBX");
  }

  if (station_ == 2) {
    // by default set to true
    hasGE21Geometry16Partitions_ = true;

    const edm::ParameterSet tmb(conf.getParameter<edm::ParameterSet>("tmbPhase2"));
    const edm::ParameterSet tmb_gem(conf.getParameter<edm::ParameterSet>("tmbPhase2GE21"));
    const edm::ParameterSet copad(conf.getParameter<edm::ParameterSet>("copadParamGE21"));
    tmbL1aWindowSize_ = tmb.getParameter<unsigned int>("tmbL1aWindowSize");
    delayGEMinOTMB_ = tmb_gem.getParameter<unsigned int>("delayGEMinOTMB");
    rollToWgPadMode_ = parseRollToWgPadMode(tmb_gem.getParameter<std::string>("gemRollToWgPadMode"));
    maxDeltaPad_ = copad.getParameter<unsigned int>("maxDeltaPad");
    maxDeltaRoll_ = copad.getParameter<unsigned int>("maxDeltaRoll");
    maxDeltaBX_ = copad.getParameter<unsigned int>("maxDeltaBX");
  }
}

void GEMClusterProcessor::clear() { clusters_.clear(); }

void GEMClusterProcessor::run(const GEMPadDigiClusterCollection* in_clusters,
                              const CSCL1TPLookupTableME11ILT* lookupTableME11ILT,
                              const CSCL1TPLookupTableME21ILT* lookupTableME21ILT) {
  // Step 1: clear the GEMInternalCluster vector
  clear();

  if (in_clusters == nullptr) {
    edm::LogWarning("GEMClusterProcessor") << "Attempt to run without valid in_clusters pointer.";
    return;
  }

  // Step 2: put coincidence clusters in GEMInternalCluster vector
  addCoincidenceClusters(in_clusters);

  // Step 3: put single clusters in GEMInternalCluster vector who are not part of any coincidence cluster
  addSingleClusters(in_clusters);

  // Step 4: translate the cluster central pad numbers into 1/8-strip number for matching with CSC trigger primitives
  doCoordinateConversion(lookupTableME11ILT, lookupTableME21ILT);
}

std::vector<GEMInternalCluster> GEMClusterProcessor::getClusters(int bx, ClusterTypes option) const {
  std::vector<GEMInternalCluster> output;

  for (const auto& cl : clusters_) {
    // valid single clusters with the right BX
    if (cl.isValid() and cl.bx() == bx) {
      // ignore the coincidence clusters
      if (option == SingleClusters and cl.isCoincidence())
        continue;
      // ignore the single clusters
      if (option == CoincidenceClusters and !cl.isCoincidence())
        continue;
      output.push_back(cl);
    }
  }
  return output;
}

void GEMClusterProcessor::addCoincidenceClusters(const GEMPadDigiClusterCollection* in_clusters) {
  // Build coincidences
  for (auto det_range = in_clusters->begin(); det_range != in_clusters->end(); ++det_range) {
    const GEMDetId& id = (*det_range).first;

    // coincidence pads are not built for ME0
    if (id.isME0())
      continue;

    // same chamber (no restriction on the roll number)
    if (id.region() != region_ or id.station() != station_ or id.chamber() != chamber_)
      continue;

    // all coincidences detIDs will have layer=1
    if (id.layer() != 1)
      continue;

    // find all corresponding ids with layer 2 and same roll that differs at most maxDeltaRoll_
    for (unsigned int roll = id.roll() - maxDeltaRoll_; roll <= id.roll() + maxDeltaRoll_; ++roll) {
      GEMDetId co_id(id.region(), id.ring(), id.station(), 2, id.chamber(), roll);

      auto co_clusters_range = in_clusters->get(co_id);

      // empty range = no possible coincidence pads
      if (co_clusters_range.first == co_clusters_range.second)
        continue;

      // now let's correlate the pads in two layers of this partition
      const auto& pads_range = (*det_range).second;
      for (auto p = pads_range.first; p != pads_range.second; ++p) {
        // ignore 8-partition GE2/1 pads
        if (id.isGE21() and p->nPartitions() == GEMPadDigiCluster::GE21) {
          hasGE21Geometry16Partitions_ = false;
          continue;
        }

        // only consider valid pads
        if (!p->isValid())
          continue;

        for (auto co_p = co_clusters_range.first; co_p != co_clusters_range.second; ++co_p) {
          // only consider valid clusters
          if (!co_p->isValid())
            continue;

          // check the match in BX
          if ((unsigned)std::abs(p->bx() - co_p->bx()) > maxDeltaBX_)
            continue;

          // get the corrected minimum and maximum of cluster 1
          int cl1_min = p->pads().front() - maxDeltaPad_;
          int cl1_max = p->pads().back() + maxDeltaPad_;

          // get the minimum and maximum of cluster 2
          int cl2_min = co_p->pads().front();
          int cl2_max = co_p->pads().back();

          // match condition
          const bool condition1(cl1_min <= cl2_min and cl1_max >= cl2_min);
          const bool condition2(cl1_min <= cl2_max and cl1_max >= cl2_max);
          const bool match(condition1 or condition2);

          if (!match)
            continue;

          auto const& p_pads = p->pads();
          auto const& co_p_pads = co_p->pads();

          const unsigned maxPads = (station_ == 2) ? CSCL1TPLookupTableME21ILT::GEMLayout::nPads
                                                   : CSCL1TPLookupTableME11ILT::GEMLayout::nPads;
          int num_unphys_pads_in_p =
              std::count_if(p_pads.begin(), p_pads.end(), [maxPads](auto pad) { return pad >= maxPads; });
          int num_unphys_pads_co_p =
              std::count_if(co_p_pads.begin(), co_p_pads.end(), [maxPads](auto pad) { return pad >= maxPads; });

          if (num_unphys_pads_in_p > 0 || num_unphys_pads_co_p > 0) {
            edm::LogWarning("GEMClusterProcessor")
                << "Encountered unphysical GEM pads when making a coincidence cluster, resetting cluster to empty.";
            clusters_.emplace_back(
                id, co_id, GEMPadDigiCluster(), GEMPadDigiCluster(), delayGEMinOTMB_, tmbL1aWindowSize_);
            continue;
          }

          // make a new coincidence
          clusters_.emplace_back(id, co_id, *p, *co_p, delayGEMinOTMB_, tmbL1aWindowSize_);
          // std::cout << clusters_.back() << std::endl;
        }
      }
    }
  }
}

void GEMClusterProcessor::addSingleClusters(const GEMPadDigiClusterCollection* in_clusters) {
  // first get the coincidences
  const std::vector<GEMInternalCluster>& coincidences = clusters_;

  // now start add single clusters
  for (auto det_range = in_clusters->begin(); det_range != in_clusters->end(); ++det_range) {
    const GEMDetId& id = (*det_range).first;

    // ignore ME0
    if (id.isME0())
      continue;

    // same chamber (no restriction on the roll number)
    if (id.region() != region_ or id.station() != station_ or id.chamber() != chamber_)
      continue;

    const auto& clusters_range = (*det_range).second;
    for (auto p = clusters_range.first; p != clusters_range.second; ++p) {
      // only consider valid clusters
      if (!p->isValid())
        continue;

      // ignore 8-partition GE2/1 pads
      if (id.isGE21() and p->nPartitions() == GEMPadDigiCluster::GE21) {
        hasGE21Geometry16Partitions_ = false;
        continue;
      }

      // ignore clusters already contained in a coincidence cluster
      if (std::find_if(std::begin(coincidences), std::end(coincidences), [p](const GEMInternalCluster& q) {
            return q.has_cluster(*p);
          }) != std::end(coincidences))
        continue;

      auto const& p_pads = p->pads();
      const unsigned maxPads =
          (station_ == 2) ? CSCL1TPLookupTableME21ILT::GEMLayout::nPads : CSCL1TPLookupTableME11ILT::GEMLayout::nPads;
      int num_unphys_pads = std::count_if(p_pads.begin(), p_pads.end(), [maxPads](auto pad) { return pad >= maxPads; });

      if (num_unphys_pads > 0) {
        edm::LogWarning("GEMClusterProcessor")
            << "Encountered unphysical GEM pads when making a single cluster, resetting cluster to empty.";
        clusters_.emplace_back(id, id, GEMPadDigiCluster(), GEMPadDigiCluster(), delayGEMinOTMB_, tmbL1aWindowSize_);
        continue;
      }

      // put the single clusters into the collection
      if (id.layer() == 1) {
        clusters_.emplace_back(id, id, *p, GEMPadDigiCluster(), delayGEMinOTMB_, tmbL1aWindowSize_);
        // std::cout << clusters_.back() << std::endl;
      } else {
        clusters_.emplace_back(id, id, GEMPadDigiCluster(), *p, delayGEMinOTMB_, tmbL1aWindowSize_);
        // std::cout << clusters_.back() << std::endl;
      }
    }
  }
}

void GEMClusterProcessor::doCoordinateConversion(const CSCL1TPLookupTableME11ILT* lookupTableME11ILT,
                                                 const CSCL1TPLookupTableME21ILT* lookupTableME21ILT) {
  const bool isPositiveEndcap = (region_ == 1);

  auto lookupRollWgRange = [&](unsigned layer, unsigned roll, unsigned firstPad, unsigned lastPad) {
    auto queryAtPad = [&](unsigned pad) -> std::pair<int, int> {
      if (station_ == 1) {
        return {static_cast<int>(
                    lookupTableME11ILT->GEM_roll_CSC_min_wg_ME11(isPositiveEndcap, chamber_, roll, layer, pad)),
                static_cast<int>(
                    lookupTableME11ILT->GEM_roll_CSC_max_wg_ME11(isPositiveEndcap, chamber_, roll, layer, pad))};
      }
      if (station_ == 2) {
        return {static_cast<int>(
                    lookupTableME21ILT->GEM_roll_CSC_min_wg_ME21(isPositiveEndcap, chamber_, roll, layer, pad)),
                static_cast<int>(
                    lookupTableME21ILT->GEM_roll_CSC_max_wg_ME21(isPositiveEndcap, chamber_, roll, layer, pad))};
      }
      return {-1, -1};
    };

    if (rollToWgPadMode_ == RollToWgPadMode::First) {
      return queryAtPad(firstPad);
    }
    if (rollToWgPadMode_ == RollToWgPadMode::Last) {
      return queryAtPad(lastPad);
    }
    auto [minWg, maxWg] = queryAtPad(firstPad);
    for (unsigned pad = firstPad + 1; pad <= lastPad; ++pad) {
      const auto [padMinWg, padMaxWg] = queryAtPad(pad);
      minWg = std::min(minWg, padMinWg);
      maxWg = std::max(maxWg, padMaxWg);
    }
    return std::pair<int, int>{minWg, maxWg};
  };

  // loop on clusters
  for (auto& cluster : clusters_) {
    if (cluster.cl1().isValid()) {
      // starting coordinates
      const unsigned layer1_first_pad = cluster.layer1_pad();
      const unsigned layer1_last_pad = layer1_first_pad + cluster.layer1_size() - 1;
      const unsigned roll = cluster.roll1();
      constexpr unsigned layer = 1;

      // calculate the 1/8-strips
      int layer1_pad_to_first_es = -1;
      int layer1_pad_to_last_es = -1;

      int layer1_pad_to_first_es_me1a = -1;
      int layer1_pad_to_last_es_me1a = -1;

      // ME1/1
      if (station_ == 1) {
        // ME1/b
        layer1_pad_to_first_es =
            lookupTableME11ILT->GEM_pad_CSC_es_ME11b(isPositiveEndcap, chamber_, roll, layer, layer1_first_pad);
        layer1_pad_to_last_es =
            lookupTableME11ILT->GEM_pad_CSC_es_ME11b(isPositiveEndcap, chamber_, roll, layer, layer1_last_pad);
        // ME1/a
        layer1_pad_to_first_es_me1a =
            lookupTableME11ILT->GEM_pad_CSC_es_ME11a(isPositiveEndcap, chamber_, roll, layer, layer1_first_pad);
        layer1_pad_to_last_es_me1a =
            lookupTableME11ILT->GEM_pad_CSC_es_ME11a(isPositiveEndcap, chamber_, roll, layer, layer1_last_pad);
      }
      // ME2/1
      if (station_ == 2) {
        layer1_pad_to_first_es =
            lookupTableME21ILT->GEM_pad_CSC_es_ME21(isPositiveEndcap, chamber_, roll, layer, layer1_first_pad);
        layer1_pad_to_last_es =
            lookupTableME21ILT->GEM_pad_CSC_es_ME21(isPositiveEndcap, chamber_, roll, layer, layer1_last_pad);
      }
      // middle 1/8-strip
      int layer1_middle_es = (layer1_pad_to_first_es + layer1_pad_to_last_es) / 2.;
      int layer1_middle_es_me1a = (layer1_pad_to_first_es_me1a + layer1_pad_to_last_es_me1a) / 2.;

      cluster.set_layer1_first_es(layer1_pad_to_first_es);
      cluster.set_layer1_last_es(layer1_pad_to_last_es);
      cluster.set_layer1_middle_es(layer1_middle_es);

      if (station_ == 1) {
        cluster.set_layer1_first_es_me1a(layer1_pad_to_first_es_me1a);
        cluster.set_layer1_last_es_me1a(layer1_pad_to_last_es_me1a);
        cluster.set_layer1_middle_es_me1a(layer1_middle_es_me1a);
      }

      // calculate the wiregroups
      const auto [roll_l1_to_min_wg, roll_l1_to_max_wg] =
          lookupRollWgRange(layer, roll, layer1_first_pad, layer1_last_pad);

      // set the values
      cluster.set_layer1_min_wg(roll_l1_to_min_wg);
      cluster.set_layer1_max_wg(roll_l1_to_max_wg);
    }

    if (cluster.cl2().isValid()) {
      // starting coordinates
      const unsigned layer2_first_pad = cluster.layer2_pad();
      const unsigned layer2_last_pad = layer2_first_pad + cluster.layer2_size() - 1;
      const unsigned roll = cluster.roll2();
      constexpr unsigned layer = 2;

      // calculate the 1/8-strips
      int layer2_pad_to_first_es = -1;
      int layer2_pad_to_last_es = -1;

      int layer2_pad_to_first_es_me1a = -1;
      int layer2_pad_to_last_es_me1a = -1;

      if (station_ == 1) {
        // ME1/b
        layer2_pad_to_first_es =
            lookupTableME11ILT->GEM_pad_CSC_es_ME11b(isPositiveEndcap, chamber_, roll, layer, layer2_first_pad);
        layer2_pad_to_last_es =
            lookupTableME11ILT->GEM_pad_CSC_es_ME11b(isPositiveEndcap, chamber_, roll, layer, layer2_last_pad);
        // ME1/a
        layer2_pad_to_first_es_me1a =
            lookupTableME11ILT->GEM_pad_CSC_es_ME11a(isPositiveEndcap, chamber_, roll, layer, layer2_first_pad);
        layer2_pad_to_last_es_me1a =
            lookupTableME11ILT->GEM_pad_CSC_es_ME11a(isPositiveEndcap, chamber_, roll, layer, layer2_last_pad);
      }

      // ME2/1
      if (station_ == 2) {
        layer2_pad_to_first_es =
            lookupTableME21ILT->GEM_pad_CSC_es_ME21(isPositiveEndcap, chamber_, roll, layer, layer2_first_pad);
        layer2_pad_to_last_es =
            lookupTableME21ILT->GEM_pad_CSC_es_ME21(isPositiveEndcap, chamber_, roll, layer, layer2_last_pad);
      }
      // middle 1/8-strip
      int layer2_middle_es = int((layer2_pad_to_first_es + layer2_pad_to_last_es) / 2.0);
      int layer2_middle_es_me1a = int((layer2_pad_to_first_es_me1a + layer2_pad_to_last_es_me1a) / 2.0);

      cluster.set_layer2_first_es(layer2_pad_to_first_es);
      cluster.set_layer2_last_es(layer2_pad_to_last_es);
      cluster.set_layer2_middle_es(layer2_middle_es);

      if (station_ == 1) {
        cluster.set_layer2_first_es_me1a(layer2_pad_to_first_es_me1a);
        cluster.set_layer2_last_es_me1a(layer2_pad_to_last_es_me1a);
        cluster.set_layer2_middle_es_me1a(layer2_middle_es_me1a);
      }

      // calculate the wiregroups
      const auto [roll_l2_to_min_wg, roll_l2_to_max_wg] =
          lookupRollWgRange(layer, roll, layer2_first_pad, layer2_last_pad);

      // set the values
      cluster.set_layer2_min_wg(roll_l2_to_min_wg);
      cluster.set_layer2_max_wg(roll_l2_to_max_wg);
    }
  }
}

std::vector<GEMCoPadDigi> GEMClusterProcessor::readoutCoPads() const {
  std::vector<GEMCoPadDigi> output;

  // loop on clusters
  for (const auto& cluster : clusters_) {
    // ignore single clusters
    if (!cluster.isCoincidence())
      continue;

    // construct coincidence pads out of the centers of the coincidence clusters
    output.emplace_back(cluster.roll2(), cluster.mid1(), cluster.mid2());
  }

  return output;
}
