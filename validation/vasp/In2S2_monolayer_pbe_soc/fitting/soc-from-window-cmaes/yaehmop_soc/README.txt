Native spin-orbit run with the bind of github.com/ac-dias/yaehmop:
  bind --soc soc.dat soc_kpoints.bind parameters_huckel.dat
soc_kpoints.bind: the k points of the DFT path, with Dump Hamil / Dump Overlap (spinor 2n x 2n
H(k), S(k) in soc_kpoints.bind.HAM/.OV). Add 'Average Properties' and a k mesh for the DOS,
Fermi level and spin moments with SOC.
