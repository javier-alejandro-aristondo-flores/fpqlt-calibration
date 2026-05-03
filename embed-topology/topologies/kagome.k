. "\n"/0:(("/"/-1_"/"\`argv 1),"/../core.k")

/ Kagome lattice on an L*L parallelogram of unit cells.
/ Each unit cell carries 3 corner-sharing-triangle sites (A;B;C),
/ giving 3*L*L vertices total. Primitive vectors a1=(2;0), a2=(1;%3),
/ with sublattice offsets A=(0;0), B=(1;0), C=(0.5;s) where s=%3%2.
/ Bonds are the unit-length edges within each triangle and across
/ adjacent cells; we recover them by Euclidean distance ~ 1.

L: .: `argv 2
n: 3*L*L
s: 0.8660254037844386

mkcoord: {[k] j: _k%L; i: L!k; x: (`f$2*i)+(`f$j); y: (`f$2*j)*s; ((x;y);(x+1.0;y);(x+0.5;y+s))}
c: ,/mkcoord'!L*L

sqd: {[a;b] d:a-b; (d[0]*d[0])+d[1]*d[1]}
near: {[i;j] d: sqd[c[i];c[j]]; $[i=j; 0; (d>0.99)&d<1.01]}
m: {[i] near[i;]'!n}'!n

emit[m;c]
