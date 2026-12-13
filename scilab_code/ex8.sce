//Exercise 8
clear;
rand("seed", 2026);
x = rand(1, 126);
g = rand(1, 126);

//METHOD 1: Direct linear convolution
y1 = conv(x, g);

//METHOD 2: Zero-pad 120 -> N = 246 (< 251, WRONG!)
X2 = fft([x, zeros(1, 120)]);
G2 = fft([g, zeros(1, 120)]);
y2 = real(ifft(X2 .* G2));

//METHOD 3: Zero-pad 125 -> N = 251 (Prime, CORRECT but slowest)
X3 = fft([x, zeros(1, 125)]);
G3 = fft([g, zeros(1, 125)]);
y3 = real(ifft(X3 .* G3));

//METHOD 4: Zero-pad 130 -> N = 256 = 2^8 (Power of 2, CORRECT & fastest)
X4 = fft([x, zeros(1, 130)]);
G4 = fft([g, zeros(1, 130)]);
y4 = real(ifft(X4 .* G4));

//Accuracy verification against Method 1
err2_first5 = max(abs(y2(1:5) - y1(1:5)));
err2_rest   = max(abs(y2(6:246) - y1(6:246)));
err2_alias  = max(abs(y2(1:5) - (y1(1:5) + y1(247:251))));
err3        = max(abs(y3 - y1));
err4_valid  = max(abs(y4(1:251) - y1));
err4_tail   = max(abs(y4(252:256)));

mprintf("=== Exercise 8: Accuracy Verification (L = 251) ===\n");
mprintf("Method 1: length = %d (reference)\n", length(y1));
mprintf("Method 2: length = %d | err(n=0..4) = %.4f (ALIASED!) | err(n=5..245) = %.3e\n", ...
    length(y2), err2_first5, err2_rest);
mprintf("          Verify wrap-around y2(0..4) == y1(0..4)+y1(246..250): diff = %.3e\n", err2_alias);
mprintf("Method 3: length = %d | max abs error vs Method 1 = %.3e (CORRECT)\n", length(y3), err3);
mprintf("Method 4: length = %d | max abs error on y4(1:251) = %.3e | max tail y4(252:256) = %.3e (CORRECT)\n\n", ...
    length(y4), err4_valid, err4_tail);

//Runtime benchmark in Scilab (3000 repetitions each)
M_runs = 3000;

tic();
for r = 1:M_runs, tmp = conv(x, g); end
t1 = toc();

tic();
for r = 1:M_runs, tmp = ifft(fft([x, zeros(1, 125)]) .* fft([g, zeros(1, 125)])); end
t3 = toc();

tic();
for r = 1:M_runs, tmp = ifft(fft([x, zeros(1, 130)]) .* fft([g, zeros(1, 130)])); end
t4 = toc();

mprintf("=== Exercise 8: Scilab Runtime Benchmark (%d runs) ===\n", M_runs);
mprintf("Method 1 (conv, direct)          : %.4f s\n", t1);
mprintf("Method 3 (FFT N = 251, prime)    : %.4f s\n", t3);
mprintf("Method 4 (FFT N = 256 = 2^8)     : %.4f s\n", t4);

//Plot aliasing error of Method 2 vs accuracy of Methods 3 & 4
f = scf(4);
clf(f);
f.figure_size = [840, 640];

// Subplot 1: First 20 samples showing Method 2 wrap-around aliasing at n = 0..4
n_zoom = 0:19;
err2_zoom = abs(y2(1:20) - y1(1:20));
subplot(2, 1, 1);
plot([-0.5, 19.5], [0, 0], "k-");
plot2d3(n_zoom, err2_zoom);
e = gce(); e.children.foreground = color("red"); e.children.thickness = 2;
plot(n_zoom, err2_zoom, "o");
e = gce(); e.children.line_mode = "off"; e.children.mark_mode = "on";
e.children.mark_style = 9; e.children.mark_size = 7;
e.children.mark_foreground = color("red"); e.children.mark_background = color("white");
xgrid();
title("$\text{Exercise 8: Method 2 Aliasing Error } |y_2(n) - y_1(n)|\ (n = 0 \dots 4 \text{ corrupted by wrap-around})$", "fontsize", 3);
xlabel("$n$", "fontsize", 3);
ylabel("$|y_2(n) - y_1(n)|$", "fontsize", 3);
ax1 = gca();
ax1.data_bounds = [-0.5, -0.05; 19.5, max(err2_zoom) * 1.2];
ax1.x_ticks = tlist(["ticks", "locations", "labels"], n_zoom, string(n_zoom));

// Subplot 2: Errors of Method 3 (N=251) and Method 4 (N=256) across all 251 samples
n_all = 0:250;
err3_vec = abs(y3 - y1);
err4_vec = abs(y4(1:251) - y1);
subplot(2, 1, 2);
plot(n_all, err3_vec, "b-", "LineWidth", 1.5);
plot(n_all, err4_vec, "g--", "LineWidth", 1.5);
xgrid();
legend(["Method 3 (N=251, prime)", "Method 4 (N=256=2^8)"], "in_upper_right");
title("$\text{Method 3 and Method 4 Error vs. Method 1 (Both Exact up to } \sim 10^{-14})$", "fontsize", 3);
xlabel("$n$", "fontsize", 3);
ylabel("$\text{Abs. Error}$", "fontsize", 3);
ax2 = gca();
ax2.data_bounds = [0, 0; 250, max([err3_vec, err4_vec]) * 1.35 + 1e-16];
ax2.margins(4) = 0.22;

