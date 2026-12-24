"""Three-grid Grid Convergence Index (GCI) verification following Celik et al. (2008)."""
import math

N3, N2, N1 = 9668, 19798, 40096
r21 = math.sqrt(N1 / N2)
r32 = math.sqrt(N2 / N3)

# Monitored quantities on coarse, medium, and fine structured grids (Moderate Baseline)
GCI_DATA = [
    ("Tw_out (K)",          305.2089, 305.1797, 305.1608, 305.10),
    ("Cooling Range (K)",     4.5911,   4.6203,   4.6392,   4.70),
    ("Net Evap (kg/s.m)",    0.06691,  0.06692,  0.06690,   None),
    ("Static dP (Pa)",      130.2180, 128.8674, 126.3293,  140.0),
]

def main():
    print(f"Grids: N3={N3}, N2={N2}, N1={N1} | r32={r32:.3f}, r21={r21:.3f}\n")
    for label, f3, f2, f1, plant in GCI_DATA:
        e21 = f2 - f1
        e32 = f3 - f2
        ea21 = abs(e21 / f1) * 100.0
        if abs(e21) < 1e-12 or abs(e32) < 1e-12 or (e32 / e21) <= 0:
            p_ord = 2.0
        else:
            p_ord = max(0.5, min(abs(math.log(abs(e32 / e21))) / math.log(r21), 4.0))
        gci_fine = (1.25 * ea21) / (r21 ** p_ord - 1.0)
        plant_str = f" | Plant={plant} (err={(f1 - plant) / plant * 100:+.2f}%)" if plant else ""
        print(f"  {label:20s}: Coarse={f3:.4f} | Med={f2:.4f} | Fine={f1:.4f} | "
              f"e_a21={ea21:.3f}% | p={p_ord:.2f} | GCI_fine={gci_fine:.3f}%{plant_str}")

if __name__ == "__main__":
    main()
