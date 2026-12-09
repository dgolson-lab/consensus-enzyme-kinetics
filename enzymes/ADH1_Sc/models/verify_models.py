"""Validate the unified Antimony file (ADH1_Sc.ant) and exported SBML (.xml) models."""
from pathlib import Path
import re
import antimony
import numpy as np
import tellurium as te

HERE = Path(__file__).resolve().parent
ANT_FILE = HERE / "ADH1_Sc.ant"

HELPER_SUBMODELS = {"ADH1_species_defs", "ADH1_enzyme_defs"}

EXPECTED_MODELS = [
    # Section 5: Primary consensus models
    "ADH1_Sc",
    "ADH1_Sc_constants_only",
    # Section 6A: Single-paper steady-state Cleland models
    "ADH1_Gould1990",
    "ADH1_Ganzhorn1987",
    "ADH1_Pal2009_Scb",
    "ADH1_Dickenson1975",
    # Section 6B: Public-repository (BioModels) yeast glycolysis models
    "ADH1_Teusink2000",
    "ADH1_Pritchard2002",
    "ADH1_Conant2007",
    "ADH1_Bruck2008",
    "ADH1_vanEunen2012",
    "ADH1_Smallbone2013",
    "ADH1_Hynne2001",
    # Section 6C: Elementary-step mechanistic models
    "ADH1_Leskovac2002_elementary",
    "ADH1_Gould1988_elementary",
]


def check_unified_antimony() -> None:
    txt = ANT_FILE.read_text(encoding="utf-8")

    # 1. Confirm te.loada loads *ADH1_Sc as the default main model
    r_def = te.loada(txt)
    expected_name = "Yeast ADH1 Consensus Kinetic Model (M4, Final)"
    assert r_def.getModel().getModelName() == expected_name, (
        f"Expected default model '{expected_name}', got '{r_def.getModel().getModelName()}'"
    )
    res_def = r_def.simulate(0, 1.0, 21)
    assert np.all(np.isfinite(res_def)), "Non-finite simulation output in default ADH1_Sc"
    print(f"  [OK] Default te.loada('ADH1_Sc.ant') -> ADH1_Sc ({expected_name})")

    # 2. Load every model in ADH1_Sc.ant via libAntimony, export SBML, and simulate
    antimony.clearPreviousLoads()
    rc = antimony.loadAntimonyString(txt)
    assert rc != -1, f"Antimony load failed: {antimony.getLastError()}"
    loaded = [m for m in antimony.getModuleNames() if m != "__main" and m not in HELPER_SUBMODELS]
    assert set(loaded) == set(EXPECTED_MODELS), (
        f"Model list mismatch: expected {EXPECTED_MODELS}, got {loaded}"
    )

    for name in EXPECTED_MODELS:
        sbml = antimony.getSBMLString(name)
        assert "<sbml" in sbml and len(sbml) > 200, f"SBML export failed for {name}"
        assert "_sys0" not in sbml, f"Unexpected submodel prefix _sys0 in {name}"
        empty_units = re.findall(r"<unitDefinition[^>]*/>", sbml)
        assert not empty_units, f"Empty unitDefinitions in {name}: {empty_units}"
        assert "<unitDefinition" in sbml, f"Missing formal SBML units in {name}"
        assert "sboTerm=" in sbml and "CHEBI:15343" in sbml and "C00084" in sbml and 'name="' in sbml, (
            f"Missing display name, SBO term, or CVTerm in {name}"
        )
        if name in ("ADH1_Sc", "ADH1_Sc_constants_only"):
            assert "credibleInterval" in sbml and "P00330" in sbml and "rhea/25290" in sbml, (
                f"Missing credibleInterval or core CVTerms in {name}"
            )
        r = te.loadSBMLModel(sbml)
        res = r.simulate(0, 1.0, 21)
        assert np.all(np.isfinite(res)), f"Non-finite simulation output in {name}"
        print(
            f"  [OK] {name:30s} (species={len(r.getFloatingSpeciesIds())}, "
            f"rxns={r.getNumReactions()})"
        )


def check_consensus_consistency() -> None:
    txt = ANT_FILE.read_text(encoding="utf-8")
    antimony.clearPreviousLoads()
    assert antimony.loadAntimonyString(txt) != -1, antimony.getLastError()

    m4 = te.loadSBMLModel(antimony.getSBMLString("ADH1_Sc"))
    m0 = te.loadSBMLModel(antimony.getSBMLString("ADH1_Sc_constants_only"))

    # Confirm all shared consensus core constants & activation energies match identically
    shared_params = (
        "MW_tetramer_kDa", "sites_per_tetramer", "default_occupancy",
        "pH_ref", "T_ref",
        "V1_0", "V2_0", "Ka_0", "Kb_0", "Kp_0", "Kq_0", "Kiq_0",
        "Keq0", "dH_Keq",
        "E_V1", "E_V2", "E_Ka", "E_Kb", "E_Kp", "E_Kq", "E_Kiq",
    )
    for p in shared_params:
        assert np.isclose(m4[p], m0[p], rtol=1e-12), f"Mismatch in {p}: {m4[p]} vs {m0[p]}"

    # Confirm scaled core constants match across pH and T (verifying identical pH splines)
    for pH, T_C in ((6.2, 20.0), (7.3, 30.0), (8.8, 37.0)):
        m4["pH"] = pH; m4["T_C"] = T_C
        m0["pH"] = pH; m0["T_C"] = T_C
        for p in ("V1", "V2", "Ka", "Kb", "Kp", "Kq", "Kiq", "Kia", "Keq"):
            assert np.isclose(m4[p], m0[p], rtol=1e-12), (
                f"Scaled mismatch in {p} at pH={pH}, T={T_C}: {m4[p]} vs {m0[p]}"
            )

    # Confirm scale_pH / scale_T boolean flags (TRUE=1 / FALSE=0)
    m4["pH"] = 6.5; m4["T_C"] = 20.0
    m4["scale_pH"] = 0; m4["scale_T"] = 0
    assert np.isclose(m4["V1"], m4["V1_0"], rtol=1e-12), "scale_pH/scale_T=FALSE failed for V1"
    assert np.isclose(m4["V2"], m4["V2_0"], rtol=1e-12), "scale_pH/scale_T=FALSE failed for V2"
    m4["scale_pH"] = 1; m4["scale_T"] = 1

    # Confirm Haldane equilibrium: at equilibrium concentrations, net rate == 0
    for name, mod in (("ADH1_Sc", m4), ("ADH1_Sc_constants_only", m0)):
        mod["pH"] = 7.3
        mod["T_C"] = 30.0
        keq_ox = float(mod["Keq"])
        mod["Ethanol"] = 10.0
        mod["NAD"] = 1.0
        mod["NADH"] = 0.1
        mod["Acetaldehyde"] = keq_ox * 10.0 * 1.0 / 0.1
        mod["ADH1"] = 1e-3
        rate = abs(float(mod.getReactionRates()[0]))
        assert rate < 1e-12, f"Haldane equilibrium violated in {name}: net rate = {rate}"

    # Confirm modular import & exact sync between convenience wrappers and model constants
    pathway = f'''
import "{ANT_FILE.as_posix()}"
model *check_pathway
  species AcH, EtOH, NADH, NAD, E_adh;
  ADH: ADH1_Sc(AcH, EtOH, NADH, NAD, E_adh);
  ADH.pH = 6.8; ADH.T_C = 25.0;
  AcH = 1.0; EtOH = 0.0; NADH = 0.2; NAD = 0.0;
  E_adh = ADH1_mg_per_mL_to_mM_sites_default(0.01);
  E_occ := ADH1_mg_per_mL_to_mM_sites_occ(0.01, 0.72);
  E_gen := ADH1_mg_per_mL_to_mM_sites(0.01, 147.0, 4, 0.72);
  Keq_def := ADH1_Keq_default(6.8, 25.0);
end
'''
    rp = te.loada(pathway)
    expected_E = (0.01 / m4["MW_tetramer_kDa"]) * m4["sites_per_tetramer"] * m4["default_occupancy"]
    assert np.isclose(rp["E_adh"], expected_E, rtol=1e-12), "mg_per_mL default wrapper out of sync"
    assert np.isclose(rp["E_occ"], expected_E, rtol=1e-12), "mg_per_mL occ wrapper out of sync"
    assert np.isclose(rp["E_gen"], expected_E, rtol=1e-12), "mg_per_mL general helper mismatch"
    assert np.isclose(rp["Keq_def"], rp["ADH_Keq"], rtol=1e-12), "Keq_default wrapper out of sync"
    res_p = rp.simulate(0, 1.0, 11)
    assert np.all(np.isfinite(res_p)) and res_p[-1, 2] > 0.0, "Modular pathway simulation failed"

    # Confirm exported SBML Level 3 Version 2 files load cleanly and match Antimony
    for xml_name, mod_name in (("ADH1_Sc.xml", "ADH1_Sc"), ("ADH1_Sc_constants_only.xml", "ADH1_Sc_constants_only")):
        rx = te.loadSBMLModel(str(HERE / xml_name))
        res = rx.simulate(0, 1.0, 11)
        assert np.all(np.isfinite(res)), f"SBML simulation failed: {xml_name}"
        rx.reset()
        ra = te.loadSBMLModel(antimony.getSBMLString(mod_name))
        assert np.isclose(rx.getReactionRates()[0], ra.getReactionRates()[0], rtol=1e-12), (
            f"SBML file {xml_name} out of sync with ADH1_Sc.ant ({mod_name})"
        )
        print(f"  [OK] {xml_name} (SBML L3V2 loaded, simulated, and synced with ADH1_Sc.ant)")

    print(
        f"  [OK] Core parameter sync, pH/T splines, scale_pH/scale_T flags, modular import, "
        f"convenience wrappers, & Haldane zero-flux verified (Keq_ox(7.3, 30 C) = {keq_ox:.4e})"
    )


def main() -> None:
    print("=== Validating unified ADH1_Sc.ant (15 models) and SBML (.xml) exports ===")
    check_unified_antimony()
    check_consensus_consistency()
    print(f"All {len(EXPECTED_MODELS)} Antimony models + 2 SBML files validated successfully!")


if __name__ == "__main__":
    main()
