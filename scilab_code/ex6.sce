//Exercise 6
clear;

function y = cconv_fft(x, h)
    x = matrix(x, 1, -1);
    h = matrix(h, 1, -1);
    N = length(x);
    if length(h) <> N then
        error("cconv_fft: Input sequences must have equal length.");
    end
    y = ifft(fft(x) .* fft(h));
    if isreal(x) & isreal(h) then
        y = real(y);
    end
endfunction

function y = cconv_direct(x, h)
    x = matrix(x, 1, -1);
    h = matrix(h, 1, -1);
    N = length(x);
    if length(h) <> N then
        error("cconv_direct: Input sequences must have equal length.");
    end
    y = zeros(1, N);
    for n = 0:(N - 1)
        s = 0;
        for m = 0:(N - 1)
            idx_h = pmodulo(n - m, N) + 1; // 1-based indexing in Scilab
            s = s + x(m + 1) * h(idx_h);
        end
        y(n + 1) = s;
    end
endfunction

//Verification Test 1: Exercise 4 sequences (N = 4)
g1 = [1, 2, 1, -1];
h1 = [0, 1/3, -1/3, 1/3];
y1_fft = cconv_fft(g1, h1);
y1_dir = cconv_direct(g1, h1);
err1 = max(abs(y1_fft - y1_dir));

mprintf("=== Exercise 6 - Test 1 (Exercise 4 sequences, N = 4) ===\n");
mprintf("y_direct = [%.6f, %.6f, %.6f, %.6f]\n", y1_dir(1), y1_dir(2), y1_dir(3), y1_dir(4));
mprintf("y_fft    = [%.6f, %.6f, %.6f, %.6f]\n", y1_fft(1), y1_fft(2), y1_fft(3), y1_fft(4));
mprintf("Max abs error = %.3e\n\n", err1);

// --- Verification Test 2: Random real sequences (N = 16) ---
grand("setsd", 2026);
N2 = 16;
x2 = grand(1, N2, "unf", -2, 2);
h2 = grand(1, N2, "unf", -2, 2);
y2_fft = cconv_fft(x2, h2);
y2_dir = cconv_direct(x2, h2);
err2 = max(abs(y2_fft - y2_dir));

mprintf("=== Exercise 6 - Test 2 (Random real sequences, N = 16) ===\n");
mprintf("Max abs error = %.3e\n\n", err2);

// --- Verification Test 3: Complex sequences (N = 8) ---
x3 = grand(1, 8, "unf", -1, 1) + %i * grand(1, 8, "unf", -1, 1);
h3 = grand(1, 8, "unf", -1, 1) + %i * grand(1, 8, "unf", -1, 1);
y3_fft = cconv_fft(x3, h3);
y3_dir = cconv_direct(x3, h3);
err3 = max(abs(y3_fft - y3_dir));

mprintf("=== Exercise 6 - Test 3 (Random complex sequences, N = 8) ===\n");
mprintf("Max abs error = %.3e\n", err3);

//Plot comparison for Test 2 (N = 16)
f = scf(2);
clf(f);
f.figure_size = [840, 640];
n2 = 0:(N2 - 1);

subplot(2, 1, 1);
plot([-0.5, N2 - 0.5], [0, 0], "k-");
plot2d3(n2, y2_dir);
e = gce(); e.children.foreground = color("blue"); e.children.thickness = 2;
plot(n2, y2_dir, "bo");
e1 = gce(); e1.children.line_mode = "off"; e1.children.mark_mode = "on";
e1.children.mark_style = 9; e1.children.mark_size = 8;
e1.children.mark_foreground = color("blue"); e1.children.mark_background = color("white");
plot(n2, y2_fft, "rx");
e2 = gce(); e2.children.line_mode = "off"; e2.children.mark_mode = "on";
e2.children.mark_style = 2; e2.children.mark_size = 7;
e2.children.mark_foreground = color("red");
xgrid();
legend([e1.children, e2.children], ["Direct circular conv", "FFT circular conv"], "in_upper_right");
title("$\text{Exercise 6: Circular Convolution Verification (Direct vs. FFT, } N = 16)$", "fontsize", 3);
xlabel("$n$", "fontsize", 3);
ylabel("$y(n)$", "fontsize", 3);
ax1 = gca();
ymin = min(y2_dir) - 1.5;
ymax = max(y2_dir) + 2.0;
ax1.data_bounds = [-0.5, ymin; N2 - 0.5, ymax];
ax1.x_ticks = tlist(["ticks", "locations", "labels"], n2, string(n2));

subplot(2, 1, 2);
diff2 = abs(y2_fft - y2_dir);
plot([-0.5, N2 - 0.5], [0, 0], "k-");
plot2d3(n2, diff2);
e = gce(); e.children.foreground = color("darkgreen"); e.children.thickness = 2;
plot(n2, diff2, "o");
e = gce(); e.children.line_mode = "off"; e.children.mark_mode = "on";
e.children.mark_style = 9; e.children.mark_size = 6;
e.children.mark_foreground = color("darkgreen"); e.children.mark_background = color("white");
xgrid();
title("$\text{Absolute Difference } |y_{\text{FFT}}(n) - y_{\text{direct}}(n)|\ (\text{Machine Precision } \sim 10^{-15})$", "fontsize", 3);
xlabel("$n$", "fontsize", 3);
ylabel("$\text{Abs. Error}$", "fontsize", 3);
ax2 = gca();
ax2.data_bounds = [-0.5, 0; N2 - 0.5, max(diff2) * 1.4 + 1e-16];
ax2.margins(4) = 0.22;
ax2.x_ticks = tlist(["ticks", "locations", "labels"], n2, string(n2));
