import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing('standard')
options.register(
    "generateLegacy1D",
    True,
    VarParsing.multiplicity.singleton,
    VarParsing.varType.bool,
    "Generate legacy 1D even/odd coordinate conversion LUTs (.txt and .mem).",
)
options.register(
    "generatePerEndcap",
    False,
    VarParsing.multiplicity.singleton,
    VarParsing.varType.bool,
    "Generate per-endcap 2D/3D/4D coordinate conversion LUTs (.txt).",
)
options.register(
    "perEndcapFormats",
    "",
    VarParsing.multiplicity.list,
    VarParsing.varType.string,
    "Comma-separated per-endcap formats to generate (default: 2d,3d,3d_layer,3d_roll,4d).",
)
options.register(
    "outputDir",
    ".",
    VarParsing.multiplicity.singleton,
    VarParsing.varType.string,
    "Output directory for per-endcap LUT files.",
)
options.register(
    "applyAlignment",
    False,
    VarParsing.multiplicity.singleton,
    VarParsing.varType.bool,
    "Apply DB CSC/GEM alignment when generating coordinate conversion LUTs (default: False = ideal geometry).",
)
options.register(
    "globalTag",
    "auto:phase2_realistic_T35",
    VarParsing.multiplicity.singleton,
    VarParsing.varType.string,
    "GlobalTag to load.",
)
options.parseArguments()

from Configuration.Eras.Era_Phase2C17I13M9_cff import Phase2C17I13M9
process = cms.Process("GEMCSCLUT", Phase2C17I13M9)

process.load('Configuration.StandardSequences.MagneticField_cff')
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
process.load('Configuration.Geometry.GeometryExtendedRun4D110Reco_cff')
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, options.globalTag, '')

process.CSCGeometryESModule.applyAlignment = cms.bool(options.applyAlignment)
process.gemGeometry.applyAlignment = cms.bool(options.applyAlignment)

process.maxEvents = cms.untracked.PSet(
    input=cms.untracked.int32(1),
)

process.source = cms.Source("EmptySource")

formats = list(options.perEndcapFormats) if options.perEndcapFormats else ["2d", "3d", "3d_layer", "3d_roll", "4d"]

process.GEMCSCLUTAnalyzer = cms.EDAnalyzer(
    "GEMCSCLUTAnalyzer",
    generateLegacy1D=cms.untracked.bool(options.generateLegacy1D),
    generatePerEndcap=cms.untracked.bool(options.generatePerEndcap),
    perEndcapFormats=cms.untracked.vstring(*formats),
    outputDir=cms.untracked.string(options.outputDir),
)

process.p = cms.Path(process.GEMCSCLUTAnalyzer)
