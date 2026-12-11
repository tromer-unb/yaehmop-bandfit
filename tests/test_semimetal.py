import sys, tempfile, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "parameter_fitter"))
from dft_bands import read_dft_bands


def fake_w90(d, overlap=0.3):
    """Minimal Wannier90 folder: 2 bands on 11 k points, band 1 max = +overlap/2, band 2 min = -overlap/2."""
    d = Path(d)
    (d / "wannier90.win").write_text("fermi_energy = 0.0\nbegin unit_cell_cart\n3 0 0\n0 3 0\n0 0 3\nend unit_cell_cart\n"
                                     "begin atoms_cart\nTi 0 0 0\nend atoms_cart\n")
    k = np.linspace(0, 0.5, 11)
    (d / "wannier90_band.kpt").write_text(f"{len(k)}\n" + "".join(f"{x} 0 0 1\n" for x in k))
    b1 = overlap / 2 - 2 * (k - 0) ** 2 * 4; b2 = -overlap / 2 + 2 * (k - 0.5) ** 2 * 4 + 0.0
    b1, b2 = np.minimum(b1, b2), np.maximum(b1, b2)
    (d / "wannier90_band.dat").write_text("".join(f"{x} {e}\n" for x, e in zip(k, b1)) + "\n" +
                                          "".join(f"{x} {e}\n" for x, e in zip(k, b2)))


class Semimetal(unittest.TestCase):
    def test_negative_gap_accepted_only_as_semimetal(self):
        with tempfile.TemporaryDirectory() as d:
            fake_w90(d)
            with self.assertRaises(ValueError):
                read_dft_bands(d, "wannier90", valence_bands=1)
            ref = read_dft_bands(d, "wannier90", valence_bands=1, semimetal=True)
            self.assertEqual(ref.nocc, 1)
            self.assertLess(ref.energies[:, 1].min() - ref.energies[:, 0].max(), 0)
            with self.assertRaises(ValueError):
                read_dft_bands(d, "wannier90", semimetal=True)   # needs valence_bands


if __name__ == "__main__":
    unittest.main()
