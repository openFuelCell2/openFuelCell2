# Plot the CSV outputs from run_simple.py using only gnuplot.
# Usage: gnuplot -c tests/battery/plot_simple.gp RESULTS_DIRECTORY FIGURE_DIRECTORY

set datafile separator ','
set terminal svg size 1100,780 noenhanced font 'DejaVu Sans,12'
set output ARG2.'/simple_voltage.svg'
set multiplot layout 2,1
set grid
set xlabel 'Time [s]'
set xrange [0:720]
set ylabel 'Cell voltage [V]'
set key top left
set title 'Discharge 0-240 s | Rest 240-480 s | Charge 480-720 s'
plot ARG1.'/curves.csv' using (strcol(1) eq 'LIB_DFN' ? column('time') : 1/0):(column('voltage')) with lines lw 2 lc rgb '#2563eb' title 'LIB_DFN: 1 mA, 1000 mol/m3', \
     '' using (strcol(1) eq 'LIB_NP' ? column('time') : 1/0):(column('voltage')) with lines lw 2 lc rgb '#d97706' title 'LIB_NP: 10 uA, 10 mol/m3', \
     '' using (strcol(1) eq 'DFN_dilute_reference' ? column('time') : 1/0):(column('voltage')) with lines lw 2 dt 2 lc rgb '#059669' title 'Binary reference: 10 uA, 10 mol/m3'
unset key
set title 'Same concentration/current: NP minus binary reference'
set ylabel 'Voltage difference [uV]'
plot ARG1.'/matched_comparison.csv' using 'time_s':'difference_uV' with lines lw 2 lc rgb '#7c3aed'
unset multiplot

set terminal svg size 1350,430 noenhanced font 'DejaVu Sans,11'
set output ARG2.'/simple_profiles.svg'
set multiplot layout 1,3
set xlabel 'Through-cell position [um]'
set ylabel 'Electrolyte concentration / initial concentration'
set xrange [10:190]
set yrange [0.91:1.09]
set object 1 rect from 90,graph 0 to 110,graph 1 behind fc rgb '#e5e7eb' fs solid 0.5 noborder
set key bottom left
set title 'After discharge: 240 s'
plot ARG1.'/profiles.csv' using (strcol(1) eq 'LIB_DFN' && strcol(2) eq 'discharge' ? column('x_um') : 1/0):'c_over_c0' with linespoints lw 2 pt 7 ps 0.4 lc rgb '#2563eb' title 'LIB_DFN', \
     '' using (strcol(1) eq 'LIB_NP' && strcol(2) eq 'discharge' ? column('x_um') : 1/0):'c_over_c0' with linespoints lw 2 pt 5 ps 0.4 lc rgb '#d97706' title 'LIB_NP', \
     '' using (strcol(1) eq 'DFN_dilute_reference' && strcol(2) eq 'discharge' ? column('x_um') : 1/0):'c_over_c0' with lines lw 2 dt 2 lc rgb '#059669' title 'Binary reference'
unset key
set title 'After rest: 480 s'
plot ARG1.'/profiles.csv' using (strcol(1) eq 'LIB_DFN' && strcol(2) eq 'rest' ? column('x_um') : 1/0):'c_over_c0' with linespoints lw 2 pt 7 ps 0.4 lc rgb '#2563eb', \
     '' using (strcol(1) eq 'LIB_NP' && strcol(2) eq 'rest' ? column('x_um') : 1/0):'c_over_c0' with linespoints lw 2 pt 5 ps 0.4 lc rgb '#d97706', \
     '' using (strcol(1) eq 'DFN_dilute_reference' && strcol(2) eq 'rest' ? column('x_um') : 1/0):'c_over_c0' with lines lw 2 dt 2 lc rgb '#059669'
set title 'After charge: 720 s'
plot ARG1.'/profiles.csv' using (strcol(1) eq 'LIB_DFN' && strcol(2) eq 'charge' ? column('x_um') : 1/0):'c_over_c0' with linespoints lw 2 pt 7 ps 0.4 lc rgb '#2563eb', \
     '' using (strcol(1) eq 'LIB_NP' && strcol(2) eq 'charge' ? column('x_um') : 1/0):'c_over_c0' with linespoints lw 2 pt 5 ps 0.4 lc rgb '#d97706', \
     '' using (strcol(1) eq 'DFN_dilute_reference' && strcol(2) eq 'charge' ? column('x_um') : 1/0):'c_over_c0' with lines lw 2 dt 2 lc rgb '#059669'
unset multiplot
