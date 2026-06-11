#
# gnuplot command file for plotting timesteps
#
#
#
#set xrange [0:1000]
#set yrange [0:1E-6]
set style data lines
set logscale x
plot "ccstar0102.res"
pause 10
plot "ccstar0103.res"
pause 10
plot "ccstar0104.res"
pause 10
plot "ccstar0105.res"
pause 10
plot "ccstar0106.res"
pause 10
plot "ccstar0107.res"
pause 10
plot "ccstar0108.res"
pause 10
plot "ccstar0109.res"
pause 10
#set term postscript eps
#set output "time.eps"
#plot "time.res"
#
exit
