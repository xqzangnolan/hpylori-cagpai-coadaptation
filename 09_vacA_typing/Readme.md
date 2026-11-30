# VacA s/m typing for Fig. 5d

This directory provides a reference implementation of the amino-acid-based
VacA s/m typing approach used in Fig. 5d. The script reads a precomputed
reference-anchored protein alignment and candidate metadata, including
the results of fragment reconstruction. It assigns s and m types from
residues homologous to positions 33 and 496 of the *H. pylori* 26695 VacA
reference protein. At position 33, A and Q are assigned to s1 and S to s2.
At position 496, R is assigned to m1 and K to m2.

The script produces isolate-level typing calls, which were grouped for
Fig. 5d as s1/m1, s1/m2, s2/m2 and Others.
