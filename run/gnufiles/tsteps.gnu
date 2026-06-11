#
# gnuplot command file for plotting timesteps
#
#
#
#set xrange [0:1000]
#set yrange [0:1E-6]
set style data lines
plot "time.res"
pause 10
#set term postscript eps
#set output "time.eps"
#plot "time.res"
#
exit
