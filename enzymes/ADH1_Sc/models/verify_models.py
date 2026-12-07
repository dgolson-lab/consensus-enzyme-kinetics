"""Validate all Antimony (.ant) and SBML (.xml) models under enzymes/ADH1_Sc/models/."""
from pathlib import Path
import numpy as np
import tellurium as te

HERE = Path(__file__).resolve().parent


def check_antimony(path: Path) -> None:
    r = te.loada(path.read_text(encoding="utf-8"))
    # Verify simulation runs cleanly without NaN/Inf
    res = r.simulate(0, 1.0, 21)
    assert np.all(np.isfinite(res)), f"Non-finite simulation output in {path.name}"
    # Check SBML round-trip export
    sbml = r.getSBML()
    assert "<sbml" in sbml and len(sbml) > 200, f"SBML export failed for {path.name}"
    print(f"  [OK] {path.relative_to(HERE)}  (species={len(r.getFloatingSpeciesIds())}, rxns={r.getNumReactions()})")


def check_consensus_consistency() -> None:
    m4 = te.loada((HERE / "ADH1_Sc.ant").read_text(encoding="utf-8"))
    m0 = te.loadSBMLModel(str(HERE / "ADH1_Sc_constants_only.xml"))
    m0_ids = set(m0.getGlobalParameterIds())
    # Confirm shared core constants match identically (handling submodel prefix in constants_only)
    for p in ("V1_0", "V2_0", "Ka_0", "Kb_0", "Kp_0", "Kq_0", "Kiq_0", "Keq0", "dH_Keq"):
        match = [pid for pid in m0_ids if pid == p or pid.endswith("_" + p)]
        assert match, f"Parameter {p} not found in ADH1_Sc_constants_only.xml"
        assert np.isclose(m4[p], m0[match[0]], rtol=1e-9), f"Mismatch in {p}: {m4[p]} vs {m0[match[0]]}"
    # Confirm Haldane equilibrium: at equilibrium concentrations, net rate == 0
    m4.pH = 7.3
    m4.T_C = 30.0
    keq_ox = float(m4["Keq"])
    m4.Ethanol = 10.0
    m4.NAD = 1.0
    m4.NADH = 0.1
    m4.Acetaldehyde = keq_ox * 10.0 * 1.0 / 0.1
    m4.ADH1 = 1e-3
    rate = abs(float(m4.getReactionRates()[0]))
    assert rate < 1e-12, f"Haldane equilibrium violated: net rate = {rate}"
    # Confirm SBML files load cleanly in Tellurium
    for xml_name in ("ADH1_Sc.xml", "ADH1_Sc_constants_only.xml"):
        rx = te.loadSBMLModel(str(HERE / xml_name))
        res = rx.simulate(0, 1.0, 11)
        assert np.all(np.isfinite(res)), f"SBML simulation failed: {xml_name}"
        print(f"  [OK] {xml_name} (SBML L3V2 loaded & simulated cleanly)")
    print(f"  [OK] Core parameter sync & Haldane zero-flux verified (Keq_ox(7.3, 30 C) = {keq_ox:.4e}, |v_eq| = {rate:.2e})")


def main() -> None:
    print("=== Validating all Antimony (.ant) and SBML (.xml) models ===")
    ant_files = sorted(HERE.glob("*.ant")) + sorted((HERE / "published").glob("*.ant"))
    for p in ant_files:
        check_antimony(p)
    check_consensus_consistency()
    print(f"All {len(ant_files)} Antimony models + 2 SBML files validated successfully!")


if __name__ == "__main__":
    main()
