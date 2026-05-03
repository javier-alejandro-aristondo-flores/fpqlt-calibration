nbrs::{[m;i] a: &m[i]; a@&a>i}
edgeline::{[i;j] ($i)," ",($j),"\n"}
coordline::{[c] (($c[0])," ",($c[1]),"\n")}
emit::{[m;c] N:#m; edges:,/{[i] j:nbrs[m;i]; ,/edgeline[i;]'j}'!N; coords:,/coordline'c; `1:"EDGES\n",edges,"COORDS\n",coords}
