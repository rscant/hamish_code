#
# gnuplot command file for plotting timesteps
#
#
#
#set xrange [0:1000]
#set yrange [0:1E-6]
set style data lines
set logscale x
plot "bbstar0102.res"
pause 10
plot "bbstar0103.res"
pause 10
plot "bbstar0104.res"
pause 10
plot "bbstar0105.res"
pause 10
plot "bbstar0106.res"
pause 10
plot "bbstar0107.res"
pause 10
plot "bbstar0108.res"
pause 10
plot "bbstar0109.res"
pause 10
#set term postscript eps
#set output "time.eps"
#plot "time.res"
#
exit
