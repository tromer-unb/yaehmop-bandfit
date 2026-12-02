"""freeze: parameters kept at their start values, out of the optimized vector. No YAeHMOP solver."""
from pathlib import Path
import sys,unittest
BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE/"USER_WORKFLOW"),str(BASE/"parameter_fitter"),str(BASE/"source")]
from fit_sparse_window import parse_freeze

SPECS=[("Ti","s","Hii"),("Ti","s","zeta1"),("Ti","d","Hii"),("Ti","d","zeta1"),("Ti","d","zeta2"),
       ("Ti","d","ratio"),("Se","s","Hii"),("Se","p","Hii"),("Se","p","zeta1"),("GLOBAL","","K")]

class Freeze(unittest.TestCase):
    def test_element_and_K(self):
        self.assertEqual(parse_freeze("Ti K",SPECS),{0,1,2,3,4,5,9})
    def test_list_shell_and_key(self):
        self.assertEqual(parse_freeze(["Ti:d","Se:p:zeta1"],SPECS),{2,3,4,5,8})
        self.assertEqual(parse_freeze("Ti:d:zeta2, K",SPECS),{4,9})
    def test_empty(self):
        self.assertEqual(parse_freeze("",SPECS),set());self.assertEqual(parse_freeze(None,SPECS),set())
    def test_unknown(self):
        with self.assertRaises(ValueError):parse_freeze("Mo",SPECS)
        with self.assertRaises(ValueError):parse_freeze("Ti:f",SPECS)

if __name__=="__main__":unittest.main()
