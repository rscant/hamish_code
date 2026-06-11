#
# gnuplot command file for plotting fitting errors
#
#
#
#set xrange [0:1000]
#set yrange [0:1E-6]
set style data lines
plot "fort.7"
pause 10
#set term postscript eps
#set output "errors.eps"
#plot "fort.7"
#
exit
