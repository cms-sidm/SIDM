import FWCore.ParameterSet.Config as cms

# Tables of DSA muons and PF muons that can be made from MiniAOD: copies of the central DSAMuonTableProducer and
# MuonExtendedTableProducer (PhysicsTools/NanoAOD, CMSSW_16_0_10) with the segment information rebuilt from the
# displaced PAT muons (see plugins/MiniAODDSAMuonTableProducer.cc).

miniAODDSAMuonTable = cms.EDProducer("MiniAODDSAMuonTableProducer",
    name = cms.string("DSAMuonMA"),
    extension = cms.bool(False),
    dsaMuons = cms.InputTag("displacedStandAloneMuons"),
    muons = cms.InputTag("linkedObjects", "muons"),
    displacedMuons = cms.InputTag("slimmedDisplacedMuons"),
    displacedMuonTrackExtras = cms.InputTag("slimmedDisplacedMuonTrackExtras"),
    primaryVertex = cms.InputTag("offlineSlimmedPrimaryVertices"),
    beamspot = cms.InputTag("offlineBeamSpot"),
    propagator = cms.string("SteppingHelixPropagatorAlong"),
    # definition G, frozen on the AOD jobs of S1 and S2 (ctau 100 mm, lumis 838, 843): |segment - propagated DSA|
    # local x, y window (cm), covering >= 99% of the DSA's own segments per station and pt bin; CSC segment count
    # sum over stations of ceil(valid CSC hits / 6), equal to the count of the track's CSC segments for every DSA
    # muon of those samples
    windowDTx = cms.double(3.),
    windowDTy = cms.double(5.),
    windowCSCx = cms.double(3.),
    windowCSCy = cms.double(5.),
    requireHitStation = cms.bool(True),
    cscCount = cms.string("ceil6"),
    writeAux = cms.bool(True),
    writeDiagnosticsV2 = cms.bool(False),
    # both half-widths times max(1, windowScalePt / pT of the DSA muon): 0 = definition G (2da1fcd0), 20 = its successor
    windowScalePt = cms.double(0.),
    layout = cms.string("full"),
    definitionTag = cms.string("unspecified"),
)

miniAODMuonExtendedTable = cms.EDProducer("MiniAODMuonExtendedTableProducer",
    name = cms.string("MuonMA"),
    extension = cms.bool(False),
    rho = cms.InputTag("fixedGridRhoFastjetAll"),
    muons = cms.InputTag("linkedObjects", "muons"),
    primaryVertex = cms.InputTag("offlineSlimmedPrimaryVertices"),
    beamspot = cms.InputTag("offlineBeamSpot"),
    jets = cms.InputTag("linkedObjects", "jets"),
    jetsFat = cms.InputTag("slimmedJetsAK8"),
    jetsSub = cms.InputTag("slimmedJetsAK8PFPuppiSoftDropPacked", "SubJets"),
    propagator = cms.string("SteppingHelixPropagatorAlong"),
    writeDiagnosticsV2 = cms.bool(False),
    layout = cms.string("full"),
    definitionTag = cms.string("unspecified"),
)


def add_miniaod_dsa_tables(process, replace=False):
    """Add the two tables to the nano sequence.

    replace=False: side by side with the central EXO tables, as separate tables DSAMuonMA and MuonMA (one row per
    DSAMuon and per Muon, same order).
    replace=True: in place of the central DSAmuonsTable and PATmuonExtendedTable, as extensions of DSAMuon and Muon.
    """
    process.load("TrackingTools.TransientTrack.TransientTrackBuilder_cfi")
    process.load("TrackPropagation.SteppingHelixPropagator.SteppingHelixPropagatorAny_cfi")
    process.load("TrackPropagation.SteppingHelixPropagator.SteppingHelixPropagatorAlong_cfi")
    process.load("RecoMuon.DetLayers.muonDetLayerGeometry_cfi")
    process.load("RecoTracker.TkDetLayers.trackerRecoGeometry_cfi")
    process.miniAODDSAMuonTable = miniAODDSAMuonTable.clone()
    process.miniAODMuonExtendedTable = miniAODMuonExtendedTable.clone()
    if replace:
        process.miniAODDSAMuonTable.name = "DSAMuon"
        process.miniAODDSAMuonTable.extension = True
        process.miniAODMuonExtendedTable.name = "Muon"
        process.miniAODMuonExtendedTable.extension = True
        for label in ("DSAmuonsTable", "PATmuonExtendedTable"):
            if hasattr(process, label):
                delattr(process, label)
    process.miniAODDSATask = cms.Task(process.miniAODDSAMuonTable, process.miniAODMuonExtendedTable)
    process.nanoTableTaskCommon.add(process.miniAODDSATask)
    return process


# the paths of the cut "pass triggers" in sidm/definitions/cuts.py
TRIGGER_PATHS = ("DoubleL2Mu23NoVtx_2Cha", "DoubleL2Mu23NoVtx_2Cha_CosmicSeed", "DoubleL2Mu25NoVtx_2Cha_Eta2p4",
                 "DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4")


def _is_mc(process):
    return hasattr(process, "nanoSequenceMC") and process.schedule.contains(process.nanoSequenceMC)


def add_analysis_columns(process):
    """Columns the analysis asked for that the NANO step writes without new code:
    - Electron_mvaFall17V2Iso, mvaFall17V2noIso and their WP80, WP90, WPL flags, under the names of Run 2 NanoAOD.
      The Run 3 NANO step computes them as user data of the electrons but writes only the Winter22 identification.
      Fall17V2 is a Run 2 training; EGM gives no Run 3 support for it.
    - Muon_time* and Muon_rpcTime*: the reco::MuonTime of the PF muon (DT and CSC combined, and RPC).
    - the PF candidates of the AK4 PUPPI jets of the Jet table (pt > 15 GeV), added to the PFCand table of standard
      NANO (which holds those of the AK8 jets above 170 GeV with |eta| <= 2.5), and the JetPFCand table of jet to
      candidate index pairs: PhysicsTools/NanoAOD jetConstituents_cff.SaveAK4JetConstituents. PFCand gets the PUPPI
      weights, the vertex association and the impact parameters of each candidate as well. FatJetPFCand then also
      pairs forward AK8 jets with those of their candidates that are AK4 constituents.
    - in TrigObj, the HLT muons that passed the last filter of one of the four paths of the trigger selection
      (DoubleL2Mu23NoVtx_2Cha, DoubleL2Mu25NoVtx_2Cha_Eta2p4 and their CosmicSeed versions). They are L2 muons
      reconstructed without the vertex constraint, which the muon selection of standard NANO (L3 muons) leaves
      out. Each path gets a bit of TrigObj_filterBits, 32 to 35, above the bits of standard NANO, so the number is
      the same in every era."""
    from PhysicsTools.NanoAOD.common_cff import Var
    from PhysicsTools.NanoAOD.jetConstituents_cff import SaveAK4JetConstituents
    for iso, src in (("Iso", "mvaIso_Fall17V2"), ("noIso", "mvaNoIso_Fall17V2")):
        setattr(process.electronTable.variables, "mvaFall17V2" + iso,
                Var("userFloat('%s')" % src, float, doc="MVA %s ID score, Fall17V2 (Run 2 training)" % iso))
        for wp, wpdoc in (("WP80", "WP80"), ("WP90", "WP90"), ("WPL", "loose WP")):
            setattr(process.electronTable.variables, "mvaFall17V2%s_%s" % (iso, wp),
                    Var("userInt('%s_%s')" % (src, wp), bool, doc="MVA %s ID %s, Fall17V2 (Run 2 training)" % (iso, wpdoc)))
    v = process.muonTable.variables
    for prefix, what in (("time", "DT and CSC combined"), ("rpcTime", "RPC")):
        setattr(v, prefix + "AtIpInOut", Var("%s().timeAtIpInOut" % prefix, float,
                doc="time at the IP for a muon moving outwards, %s (ns); 0 if %sNDof is 0" % (what, prefix)))
        setattr(v, prefix + "AtIpInOutErr", Var("%s().timeAtIpInOutErr" % prefix, float, doc="its uncertainty (ns)"))
        setattr(v, prefix + "AtIpOutIn", Var("%s().timeAtIpOutIn" % prefix, float,
                doc="time at the IP for a muon moving inwards, %s (ns); 0 if %sNDof is 0" % (what, prefix)))
        setattr(v, prefix + "AtIpOutInErr", Var("%s().timeAtIpOutInErr" % prefix, float, doc="its uncertainty (ns)"))
        setattr(v, prefix + "NDof", Var("%s().nDof" % prefix, "int", doc="number of measurements of the %s time" % what))
    SaveAK4JetConstituents(process)
    c = process.pfCandidatesTable.variables
    c.puppiWeight = Var("puppiWeight()", float, doc="PUPPI weight (pt and mass are weighted with it)", precision=10)
    c.puppiWeightNoLep = Var("puppiWeightNoLep()", float, doc="PUPPI weight computed without leptons", precision=10)
    c.fromPV = Var("fromPV()", "uint8", doc="association to the leading vertex: 0 none, 1 loose, 2 tight, 3 used in its fit")
    c.dz = Var("?hasTrackDetails()?dz():-999", float, doc="dz of the track (cm); -999 without track details", precision=10)
    c.d0 = Var("?hasTrackDetails()?dxy():-999", float, doc="dxy of the track (cm); -999 without track details", precision=10)
    m = process.triggerObjectTable.selections.Muon
    passed = [(p, "path('HLT_%s_v*',1,0)" % p) for p in TRIGGER_PATHS]
    m.sel = "(%s) || (type(83) && (%s))" % (m.sel.value(), " || ".join(s for _, s in passed))
    for bit, (p, s) in enumerate(passed, start=32):
        m.qualityBits.append(cms.PSet(selection=cms.string(s), doc=cms.string(p + " (last filter)"), bit=cms.uint32(bit)))
    return process


def add_production_tables(process, windowScalePt, definitionTag, diagnostics=False):
    """Standard NANO plus what SIDM reads from the EXO customisation: the DSA muon kinematics and the central PF muon
    extension (simple tables), the generator vertex and momentum precision (MC), and the two tables in the production
    layout, as extensions of DSAMuon and Muon: the definition under the standard names (DSAMuon_nSegments,
    nDTSegments, nCSCSegments, muonMatch1..5, muonMatch1..5idx, outerEta, outerPhi; Muon_outerEta, outerPhi), the
    counters and the timing of the DSA muons; plus the columns of add_analysis_columns. windowScalePt: 0 = definition
    G, 20 = its successor (no default on purpose). diagnostics=True adds the auxiliary table DSAMuonSeg and the
    diagnostic columns."""
    from PhysicsTools.NanoAOD.custom_exo_cff import DSAmuonsSimpleTable, PATmuonExtendedSimpleTable, update_genParticleTable
    process.DSAmuonsSimpleTable = DSAmuonsSimpleTable.clone()
    process.PATmuonExtendedSimpleTable = PATmuonExtendedSimpleTable.clone()
    process = add_miniaod_dsa_tables(process, replace=True)
    for t in (process.miniAODDSAMuonTable, process.miniAODMuonExtendedTable):
        t.layout = "production"
        t.definitionTag = definitionTag
        t.writeDiagnosticsV2 = diagnostics
    process.miniAODDSAMuonTable.windowScalePt = float(windowScalePt)
    process.miniAODDSAMuonTable.writeAux = diagnostics
    process.miniAODDSATask.add(process.DSAmuonsSimpleTable, process.PATmuonExtendedSimpleTable)
    if _is_mc(process):
        process = update_genParticleTable(process)
    return add_analysis_columns(process)


def add_lean_diag_tables(process, windowScalePt, definitionTag="unspecified"):
    """Development layout: standard NANO, the DSA kinematics, and the two tables in the full layout as extensions of
    DSAMuon and Muon (the sets under their prefixes, G_*, ref_*, ex_*, rb3_*, gOuter*), with the auxiliary table and
    the diagnostic columns. The central algorithm's columns keep their standard names and hold its MiniAOD defaults:
    not for analysis."""
    from PhysicsTools.NanoAOD.custom_exo_cff import DSAmuonsSimpleTable
    process.DSAmuonsSimpleTable = DSAmuonsSimpleTable.clone()
    process = add_miniaod_dsa_tables(process, replace=True)
    process.miniAODDSATask.add(process.DSAmuonsSimpleTable)
    process.miniAODDSAMuonTable.windowScalePt = float(windowScalePt)
    process.miniAODDSAMuonTable.definitionTag = definitionTag
    process.miniAODDSAMuonTable.writeAux = True
    process.miniAODDSAMuonTable.writeDiagnosticsV2 = True
    process.miniAODMuonExtendedTable.writeDiagnosticsV2 = True
    return process


def add_diag_columns(process):
    """Switch the diagnostic columns on in tables already added (side-by-side configuration)."""
    process.miniAODDSAMuonTable.writeDiagnosticsV2 = True
    process.miniAODMuonExtendedTable.writeDiagnosticsV2 = True
    return process


def remove_aod_only_tables(process):
    """Remove the EXO tables whose inputs MiniAOD does not hold (DT and CSC rechits for the MDS clusters, generalTracks for the DSA vertex table)."""
    for label in ("cscMDSshowerTable", "dtMDSshowerTable", "DSAmuonVertexTable"):
        if hasattr(process, label):
            delattr(process, label)
    return process
