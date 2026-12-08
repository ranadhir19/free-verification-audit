#!/usr/bin/env python3
"""Independent recomputation of the FV-E3 Section 9.5 sensitivity arithmetic.

Inputs are the FV paper's OWN deposited artefacts (not the companion):
  - measured error rate p = corpus_stats.json p_error (0.2769717418810628)
  - honest-arm bits = table7.json / table8.json (1.206058886456204)
  - oracle-structure bits = table5.json oracle.bits (0.729411119305869)
  - static bar = bar.json static entry (rho* 0.7474840553041384, 1.9855536075877642)

The breakevens are PURE Lemma-1 arithmetic: a constraint supplying B bits
clears the static bar iff odds(p_c) >= odds(p) * 2**(-B). They state how
wrong the imported p_c would have to be to change a conclusion; they do NOT
verify p_c itself. p_c = 0.0882 is NOT recomputed here: no derivation or
operating-point inputs for it exist in the FV records (see DEPOSIT_RECORD.md).
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(
    HERE, "..", "rebuild", "results")


def odds(p):
    return p / (1 - p)


def inv_odds(o):
    return o / (1 + o)


def main():
    cs = json.load(open(os.path.join(RESULTS, "corpus_stats.json")))
    bar = json.load(open(os.path.join(RESULTS, "bar.json")))
    t5 = json.load(open(os.path.join(RESULTS, "table5.json")))
    t7 = json.load(open(os.path.join(RESULTS, "table7.json")))

    p = cs["p_error"]
    # honest arm = leakage-free temporal holdout, structure + target identity
    honest_bits = t7["structure_target"]["honest"]["bits"]
    oracle_bits = t5["oracle"]["bits"]

    print(f"p = {p!r}")
    print(f"honest-arm bits = {honest_bits!r}")
    print(f"oracle bits = {oracle_bits!r}")

    # 1. static bar (bar.json static entry)
    omr = odds(0.0882) / odds(p)
    rho_star = 1 - omr
    bits = math.log2(1 / omr)
    print(f"static bar: rho*={rho_star:.6f} (bar.json "
          f"{bar['static']['rho_star']:.6f}), "
          f"bits={bits:.6f} (bar.json {bar['static']['bits']:.6f})")
    assert abs(rho_star - bar["static"]["rho_star"]) < 1e-9
    assert abs(bits - bar["static"]["bits"]) < 1e-9

    # 2. Section 9.5 p_c-function values
    for pc, printed in [(0.05, 2.864), (0.10, 1.786),
                        (0.12, 1.490), (0.15, 1.118)]:
        val = math.log2(odds(p) / odds(pc))
        print(f"bar at p_c={pc}: {val:.3f} (printed {printed})")
        assert abs(round(val, 3) - printed) < 0.001

    # 3. breakevens
    for name, b, printed in [("honest arm", honest_bits, 0.142),
                             ("oracle bound", oracle_bits, 0.188)]:
        be = inv_odds(odds(p) * 2 ** (-b))
        print(f"breakeven {name}: B={b:.6f} -> p_c >= {be:.6f} "
              f"(printed {printed})")
        assert abs(round(be, 3) - printed) < 0.001

    print(f"+61% check: 0.0882 x 1.61 = {0.0882 * 1.61:.6f}; "
          f"0.142/0.0882 = {0.142 / 0.0882:.4f}")
    print("ALL SENSITIVITY CHECKS PASS (Lemma-1 arithmetic on FV's own "
          "deposited numbers; p_c = 0.0882 itself NOT verified — see "
          "DEPOSIT_RECORD.md)")


if __name__ == "__main__":
    main()
