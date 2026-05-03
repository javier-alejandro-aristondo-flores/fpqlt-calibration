. "\n"/0:(("/"/-1_"/"\`argv 1),"/../core.k")

/ Haldane lattice on a regular hexagonal honeycomb flake.
/ Order=N produces the honeycomb flake of polar depth N: the union of
/ (3N^2 - 3N + 1) hexagons whose centres lie at hex distance <= N-1
/ from the origin. Each hexagon contributes its 6 vertex atoms (in
/ honeycomb (n, m, sub) coordinates); shared atoms are deduplicated.
/ The flake has exactly 6 N^2 atoms; only nearest-neighbour edges are
/ enumerated (3 N (3N-1) of them in the bulk-and-boundary count). The
/ Haldane model's NNN structure is geometric and the chirality phase
/ derived from the planar coordinates emitted below; downstream
/ consumers (notably fpqlt-calibration's compose.py) compute the NNN
/ pairs by searching for sublattice-matched sites that share an NN.

N: .: `argv 2
$[N>0; ; '"haldane.k requires order >= 1"]

lo: 1-N
hi: N-1
range1: lo+!(1+hi-lo)
absof::{$[x<0; -x; x]}
hexd::{[ij] (absof ij[0]) | (absof ij[1]) | (absof ij[0]+ij[1])}
hexpairs: ,/{[i] {[i;j] (i;j)}[i;]'range1}'range1
N1: N-1
mask: {~N1<hexd[x]}'hexpairs
centres: hexpairs[&mask]

/ Each hexagonal cell at centre (hi, hj) carries six atoms in the
/ canonical (n, m, sub) labelling. A and B sublattices alternate via
/ the sub coordinate.
hexAtoms::{[hi;hj] ((hi;hj;0); (hi;hj;1); (hi+1;hj;0); (hi+1;hj-1;1); (hi+1;hj-1;0); (hi;hj-1;1))}
allAtoms: ,/{hexAtoms[x[0]; x[1]]}'centres
uniqueAtoms: ?allAtoms

/ Cartesian planar embedding: r = n a1 + m a2 + sub delta, with
/   a1    = (3/2,  sqrt(3)/2)
/   a2    = (3/2, -sqrt(3)/2)
/   delta = (1, 0)
s: 0.8660254037844386
posOf::{[atom] ((1.5*atom[0])+(1.5*atom[1])+`f$atom[2]; (s*atom[0])-s*atom[1])}
posList: posOf'uniqueAtoms
sortKey: {(x[1]; x[0])}'posList
order: <sortKey
sortedPos: posList[order]
nn: #sortedPos

/ Adjacency: bond iff |r_i - r_j| approximately equal to 1 (the unit
/ NN bond length in the embedding).
distSq::{[a;b] dx:b[0]-a[0]; dy:b[1]-a[1]; (dx*dx)+dy*dy}
isNbr::{[a;b] r: distSq[a;b]; (~0.999>r) & (~r>1.001)}

m: {[i] {[i;j] $[i=j; 0; isNbr[sortedPos[i]; sortedPos[j]]]}[i;]'!nn}'!nn

emit[m;sortedPos]
