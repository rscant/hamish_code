#
# gnuplot command file for plotting species thermal conductivity
#
#
#
#set xrange [0:1000]
#set yrange [0:1E-6]
set style data lines
#
plot "cond01.res"
pause 10
#
plot "cond02.res"
pause 10
#
plot "cond03.res"
pause 10
#
plot "cond04.res"
pause 10
#
plot "cond05.res"
pause 10
#
plot "cond06.res"
pause 10
#
plot "cond07.res"
pause 10
#
plot "cond08.res"
pause 10
#
plot "cond09.res"
pause 10
#
plot "cond10.res"
pause 10
#
plot "cond11.res"
pause 10
#
plot "cond12.res"
pause 10
#
plot "cond13.res"
pause 10
#
plot "cond14.res"
pause 10
#
plot "cond15.res"
pause 10
#
plot "cond16.res"
pause 10
#
plot "cond17.res"
pause 10
#
plot "cond18.res"
pause 10
#
#set term postscript eps
#set output "cpfits.eps"
#plot "cpfits.res"
#
#set term wxt 0
#plot "cpdfit.res"
#pause 10
#set term postscript eps
#set output "cpdfit.eps"
#plot "cpdfit.res"
#
exit
