f(x)=c/((x-a)**2+b)+d/sqrt(x)
fit f(x) 'lorenz.dat' via a,b,c,d

set xrange [0:1]
set yrange [0:4]

plot f(x) title 'Nonlinear Fit', 'lorenz.dat' title 'Data'
