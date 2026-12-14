_BASE_DIR = "L1Trigger/CSCTriggerPrimitives/data/GEMCSC/CoordinateConversion"


def _endcap_pair(stem, suffix):
    return [
        f"{_BASE_DIR}/{stem}_positive_endcap_{suffix}.txt",
        f"{_BASE_DIR}/{stem}_negative_endcap_{suffix}.txt",
    ]


def set_gem_coordinate_conversion(
    process,
    pad_to_es_me11a_files=None,
    pad_to_es_me11b_files=None,
    pad_to_es_me21_files=None,
    roll_to_min_wg_me11_files=None,
    roll_to_max_wg_me11_files=None,
    roll_to_min_wg_me21_files=None,
    roll_to_max_wg_me21_files=None,
):
    """Set optional per-endcap [positive, negative] GEM-CSC coordinate conversion LUTs.
    Any argument left as None keeps the existing parameter value (empty by default -> legacy 1D LUTs).
    """
    ep = process.CSCL1TPLookupTableEP
    if pad_to_es_me11a_files is not None:
        ep.padToEsME11aEndcapFiles = pad_to_es_me11a_files
    if pad_to_es_me11b_files is not None:
        ep.padToEsME11bEndcapFiles = pad_to_es_me11b_files
    if pad_to_es_me21_files is not None:
        ep.padToEsME21EndcapFiles = pad_to_es_me21_files
    if roll_to_min_wg_me11_files is not None:
        ep.rollToMinWgME11EndcapFiles = roll_to_min_wg_me11_files
    if roll_to_max_wg_me11_files is not None:
        ep.rollToMaxWgME11EndcapFiles = roll_to_max_wg_me11_files
    if roll_to_min_wg_me21_files is not None:
        ep.rollToMinWgME21EndcapFiles = roll_to_min_wg_me21_files
    if roll_to_max_wg_me21_files is not None:
        ep.rollToMaxWgME21EndcapFiles = roll_to_max_wg_me21_files
    return process


def _apply_format(
    process,
    pad_suffix,
    roll_suffix,
    pad_to_es_me11a_files=None,
    pad_to_es_me11b_files=None,
    pad_to_es_me21_files=None,
    roll_to_min_wg_me11_files=None,
    roll_to_max_wg_me11_files=None,
    roll_to_min_wg_me21_files=None,
    roll_to_max_wg_me21_files=None,
):
    return set_gem_coordinate_conversion(
        process,
        pad_to_es_me11a_files=(
            pad_to_es_me11a_files if pad_to_es_me11a_files is not None else _endcap_pair("GEMCSCLUT_pad_es_ME1a", pad_suffix)
        ),
        pad_to_es_me11b_files=(
            pad_to_es_me11b_files if pad_to_es_me11b_files is not None else _endcap_pair("GEMCSCLUT_pad_es_ME1b", pad_suffix)
        ),
        pad_to_es_me21_files=(
            pad_to_es_me21_files if pad_to_es_me21_files is not None else _endcap_pair("GEMCSCLUT_pad_es_ME21", pad_suffix)
        ),
        roll_to_min_wg_me11_files=(
            roll_to_min_wg_me11_files
            if roll_to_min_wg_me11_files is not None
            else _endcap_pair("GEMCSCLUT_roll_min_wg_ME11", roll_suffix)
        ),
        roll_to_max_wg_me11_files=(
            roll_to_max_wg_me11_files
            if roll_to_max_wg_me11_files is not None
            else _endcap_pair("GEMCSCLUT_roll_max_wg_ME11", roll_suffix)
        ),
        roll_to_min_wg_me21_files=(
            roll_to_min_wg_me21_files
            if roll_to_min_wg_me21_files is not None
            else _endcap_pair("GEMCSCLUT_roll_min_wg_ME21", roll_suffix)
        ),
        roll_to_max_wg_me21_files=(
            roll_to_max_wg_me21_files
            if roll_to_max_wg_me21_files is not None
            else _endcap_pair("GEMCSCLUT_roll_max_wg_ME21", roll_suffix)
        ),
    )


def set_gem_coordinate_conversion_2d(
    process,
    pad_to_es_me11a_files=None,
    pad_to_es_me11b_files=None,
    pad_to_es_me21_files=None,
    roll_to_min_wg_me11_files=None,
    roll_to_max_wg_me11_files=None,
    roll_to_min_wg_me21_files=None,
    roll_to_max_wg_me21_files=None,
):
    """Use per-endcap 2D coordinate conversion LUTs:
    pad->es: (chamber, pad) [ME11/ME21: 6912 entries].
    roll->wg: (chamber, roll) [ME11/ME21: 288 entries].
    """
    return _apply_format(
        process,
        "2d",
        "2d",
        pad_to_es_me11a_files,
        pad_to_es_me11b_files,
        pad_to_es_me21_files,
        roll_to_min_wg_me11_files,
        roll_to_max_wg_me11_files,
        roll_to_min_wg_me21_files,
        roll_to_max_wg_me21_files,
    )


def set_gem_coordinate_conversion_3d_layer(
    process,
    pad_to_es_me11a_files=None,
    pad_to_es_me11b_files=None,
    pad_to_es_me21_files=None,
    roll_to_min_wg_me11_files=None,
    roll_to_max_wg_me11_files=None,
    roll_to_min_wg_me21_files=None,
    roll_to_max_wg_me21_files=None,
):
    """Use per-endcap 3D (layer-resolved) coordinate conversion LUTs:
    pad->es: (chamber, layer, pad) [ME11/ME21: 13824 entries].
    roll->wg: (chamber, roll, layer) [ME11/ME21: 576 entries].
    """
    return _apply_format(
        process,
        "3d_layer",
        "3d",
        pad_to_es_me11a_files,
        pad_to_es_me11b_files,
        pad_to_es_me21_files,
        roll_to_min_wg_me11_files,
        roll_to_max_wg_me11_files,
        roll_to_min_wg_me21_files,
        roll_to_max_wg_me21_files,
    )


def set_gem_coordinate_conversion_3d_roll(
    process,
    pad_to_es_me11a_files=None,
    pad_to_es_me11b_files=None,
    pad_to_es_me21_files=None,
    roll_to_min_wg_me11_files=None,
    roll_to_max_wg_me11_files=None,
    roll_to_min_wg_me21_files=None,
    roll_to_max_wg_me21_files=None,
):
    """Use per-endcap 3D (roll-resolved for pad->es, layer-resolved for roll->wg) LUTs:
    pad->es: (chamber, roll, pad) [ME11: 55296, ME21: 110592 entries].
    roll->wg: (chamber, roll, layer) [ME11/ME21: 576 entries].
    """
    return _apply_format(
        process,
        "3d_roll",
        "3d",
        pad_to_es_me11a_files,
        pad_to_es_me11b_files,
        pad_to_es_me21_files,
        roll_to_min_wg_me11_files,
        roll_to_max_wg_me11_files,
        roll_to_min_wg_me21_files,
        roll_to_max_wg_me21_files,
    )


def set_gem_coordinate_conversion_4d(
    process,
    pad_to_es_me11a_files=None,
    pad_to_es_me11b_files=None,
    pad_to_es_me21_files=None,
    roll_to_min_wg_me11_files=None,
    roll_to_max_wg_me11_files=None,
    roll_to_min_wg_me21_files=None,
    roll_to_max_wg_me21_files=None,
):
    """Use per-endcap 4D coordinate conversion LUTs indexed by (chamber, roll, layer, pad).
    ME11: 36 chambers x 8 rolls x 2 layers x 192 pads = 110592 entries.
    ME21: 18 chambers x 16 rolls x 2 layers x 384 pads = 221184 entries.
    """
    return _apply_format(
        process,
        "4d",
        "4d",
        pad_to_es_me11a_files,
        pad_to_es_me11b_files,
        pad_to_es_me21_files,
        roll_to_min_wg_me11_files,
        roll_to_max_wg_me11_files,
        roll_to_min_wg_me21_files,
        roll_to_max_wg_me21_files,
    )


def set_gem_roll_to_wg_pad_mode(process, mode="envelope"):
    """Set gemRollToWgPadMode ('envelope', 'first', or 'last') on all CSC TP producers in process."""
    if mode not in ("envelope", "first", "last"):
        raise ValueError(f"Unsupported gemRollToWgPadMode: {mode!r} (expected 'envelope', 'first', or 'last')")
    updated = False
    for prod in process.producers_().values():
        if prod.type_() == "CSCTriggerPrimitivesProducer":
            prod.tmbPhase2GE11.gemRollToWgPadMode = mode
            prod.tmbPhase2GE21.gemRollToWgPadMode = mode
            updated = True
    if not updated:
        raise RuntimeError("No CSCTriggerPrimitivesProducer found in process")
    return process


def set_gem_roll_to_wg_pad_mode_first(process):
    """Use only the cluster's first pad for 4D roll->wg coordinate conversion LUTs."""
    return set_gem_roll_to_wg_pad_mode(process, "first")


def set_gem_roll_to_wg_pad_mode_last(process):
    """Use only the cluster's last pad for 4D roll->wg coordinate conversion LUTs."""
    return set_gem_roll_to_wg_pad_mode(process, "last")
