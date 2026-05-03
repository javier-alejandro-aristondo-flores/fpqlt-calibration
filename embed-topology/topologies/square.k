. "\n"/0:(("/"/-1_"/"\`argv 1),"/../core.k")

L: .: `argv 2
n: L*L

absof::{$[x<0; -x; x]}
i: !n
rows: _i%L
cols: L!i

rowdiff: rows -/: rows
coldiff: cols -/: cols
absrowdiff: {absof x}''rowdiff
abscoldiff: {absof x}''coldiff

/ adjacent iff (rows differ by 1 and cols match) OR (cols differ by 1 and rows match)
m: ((1=absrowdiff) & (0=abscoldiff)) | ((1=abscoldiff) & (0=absrowdiff))

c: {[k] (`f$ L!k; `f$ _k%L)}'!n

emit[m;c]
