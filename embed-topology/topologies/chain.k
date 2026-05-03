. "\n"/0:(("/"/-1_"/"\`argv 1),"/../core.k")

n: .: `argv 2

absof::{$[x<0; -x; x]}
m: 1={absof x}''(!n)-/:!n
c: {[i] (`f$i; 0.0)}'!n

emit[m;c]
