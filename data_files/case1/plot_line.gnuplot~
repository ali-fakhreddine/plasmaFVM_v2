### First window
set terminal qt 1 enhanced font "Times,14"
set datafile separator ","
set datafile columnheaders

set xlabel "x" font "Times,18"
set ylabel "{/Symbol f}" font ",18"

set xrange [-0.0001:0.0031]
set yrange [-1:1]

unset arrow
unset label
set arrow 1 from 2.1024e-4,-1 to 2.1024e-4,1 nohead lc rgb "red" lw 2 dashtype 2
set label 1 "{/Symbol l}_{D,th} = 0.21024 mm" at 0.00065,0.75 center tc rgb "red" font ",12"
set object circle at 2.1024e-4,0.24 size 0.00002 fs empty border lc rgb "blue" lw 2

plot "line.csv" using 7:6 smooth csplines title "{/Symbol f}" lc rgb "black" lw 2, \
     "line.csv" using 7:8 smooth csplines title "Reference" lc rgb "red" lw 2 dashtype 2


### Second window
set terminal qt 2 enhanced font "Times,14"
set datafile separator ","
set datafile columnheaders

set xlabel "x" font "Times,18"
set ylabel "n_e, n_i" font ",18"

set xrange [0:0.003]
set yrange [*:*]

unset arrow
unset label
unset object
set key top center
set arrow 1 from 0,1e17 to 0.003,1e17 nohead lc rgb "red" lw 2 dashtype 2
set label 1 "n_0 = 10^{17}" at 0.0015,1.11e17 center tc rgb "red"

plot "line.csv" using 7:4 smooth csplines title "n_e" lc rgb "black" lw 2, \
     "line.csv" using 7:5 smooth csplines title "n_i" lc rgb "red" lw 2


### Third window
set terminal qt 3 enhanced font "Times,14"
set datafile separator ","
set datafile columnheaders

set xlabel "x" font "Times,18"
set ylabel "{/:Bold E}_x" font ",18"
set yrange [-7000:2000]

unset arrow
unset label
unset object
set key top center


plot "line.csv" using 7:1 smooth csplines title "{/:Bold E}_x" lc rgb "black" lw 2, \
     "line.csv" using 7:8 smooth csplines title "Reference" lc rgb "red" lw 2 dashtype 2


### Fourth window
set terminal qt 4 enhanced font "Times,14"
set datafile separator ","
set datafile columnheaders

set xlabel "x" font "Times,18"
set ylabel "{/:Bold E}_y" font ",18"

unset arrow
unset label
unset object
set key top center


plot "line.csv" using 7:2 smooth csplines title "{/:Bold E}_y" lc rgb "black" lw 2, \
     "line.csv" using 7:8 smooth csplines title "Reference" lc rgb "red" lw 2 dashtype 2