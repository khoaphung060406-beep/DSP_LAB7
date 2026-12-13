
//Exercise 5
clear;
f = scf(1);
clf(f);
f.figure_size = [840, 640];

N = 20;
n = 0:(N - 1);
x = sin(2 * %pi * 2 * n / N);

//Continuous envelope solely to visualize the 2 complete sine cycles
n_cont = linspace(0, N - 1, 400);
x_cont = sin(2 * %pi * 2 * n_cont / N);

//Compute 20 point DFT via FFT and clean floating-point roundoff
X = fft(x);
X_clean = X;
X_clean(abs(real(X_clean)) < 1e-12) = %i * imag(X_clean(abs(real(X_clean)) < 1e-12));
X_clean(abs(imag(X_clean)) < 1e-12) = real(X_clean(abs(imag(X_clean)) < 1e-12));

k = 0:(N - 1);
mag_X = abs(X_clean);

//Print non zero DFT coefficients to console
mprintf("=== Exercise 5: Non-zero 20-point DFT coefficients ===\n");
for idx = 1:N
    if abs(X(idx)) > 1e-9 then
        mprintf("k = %2d : X(%d) = %+.4f %+.4fj   (|X| = %.4f)\n", ...
            k(idx), k(idx), real(X(idx)), imag(X(idx)), abs(X(idx)));
    end
end

//Subplot 1: Discrete-time signal x(n)
subplot(2, 1, 1);
plot([-0.5, 19.5], [0, 0], "k-");
plot(n_cont, x_cont, "c--", "LineWidth", 1);
plot2d3(n, x);
e = gce(); e.children.foreground = color("blue"); e.children.thickness = 2;
plot(n, x, "o");
e = gce(); e.children.line_mode = "off"; e.children.mark_mode = "on";
e.children.mark_style = 9; e.children.mark_size = 7;
e.children.mark_foreground = color("blue"); e.children.mark_background = color("white");
xgrid();
title("$\text{Exercise 5(a): Signal } x(n) = \sin\!\left(\frac{2\pi \cdot 2n}{20}\right),\ 0 \le n \le 19$", "fontsize", 3);
xlabel("$n$", "fontsize", 3);
ylabel("$x(n)$", "fontsize", 3);
ax1 = gca();
ax1.data_bounds = [-0.5, -1.2; 19.5, 1.2];
ax1.x_ticks = tlist(["ticks", "locations", "labels"], n, string(n));

//Subplot 2: DFT Magnitude Spectrum |X(k)|
subplot(2, 1, 2);
plot([-0.5, 19.5], [0, 0], "k-");
plot2d3(k, mag_X);
e = gce(); e.children.foreground = color("red"); e.children.thickness = 2;
plot(k, mag_X, "o");
e = gce(); e.children.line_mode = "off"; e.children.mark_mode = "on";
e.children.mark_style = 9; e.children.mark_size = 7;
e.children.mark_foreground = color("red"); e.children.mark_background = color("white");
xgrid();
title("$\text{Exercise 5(b): 20-Point DFT Magnitude } |X(k)|\ (X(2) = -10j,\ X(18) = +10j)$", "fontsize", 3);
xlabel("$k$", "fontsize", 3);
ylabel("$|X(k)|$", "fontsize", 3);
ax2 = gca();
ax2.data_bounds = [-0.5, -1.0; 19.5, 11.5];
ax2.margins(4) = 0.22;
ax2.x_ticks = tlist(["ticks", "locations", "labels"], k, string(k));

