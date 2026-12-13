//Exercise 7
clear;

function y = lconv_fft(x, h)
    x = matrix(x, 1, -1);
    h = matrix(h, 1, -1);
    L1 = length(x);
    L2 = length(h);
    // Exact length of linear convolution
    L = L1 + L2 - 1;
    // Next power of 2 >= L for fast Radix-2 FFT
    N = 2^ceil(log2(L));

    x_pad = [x, zeros(1, N - L1)];
    h_pad = [h, zeros(1, N - L2)];

    y_full = ifft(fft(x_pad) .* fft(h_pad));
    // Keep only the L valid linear-convolution samples
    y = y_full(1:L);
    if isreal(x) & isreal(h) then
        y = real(y);
    end
endfunction

//Verification Test 1: Simple unequal-length sequences (L1 = 4, L2 = 3)
x1 = [1, 2, 3, 4];
h1 = [2, -1, 3];
y1_fft  = lconv_fft(x1, h1);
y1_conv = conv(x1, h1);
err1 = max(abs(y1_fft - y1_conv));

mprintf("=== Exercise 7 - Test 1 (L1 = 4, L2 = 3, L = 6) ===\n");
mprintf("conv()    = [%.4f, %.4f, %.4f, %.4f, %.4f, %.4f]\n", ...
    y1_conv(1), y1_conv(2), y1_conv(3), y1_conv(4), y1_conv(5), y1_conv(6));
mprintf("lconv_fft = [%.4f, %.4f, %.4f, %.4f, %.4f, %.4f]\n", ...
    y1_fft(1), y1_fft(2), y1_fft(3), y1_fft(4), y1_fft(5), y1_fft(6));
mprintf("Max abs error = %.3e\n\n", err1);

//Verification Test 2: Random unequal-length sequences (L1 = 15, L2 = 10)
grand("setsd", 2026);
L1 = 15;
L2 = 10;
L = L1 + L2 - 1; // 24
x2 = grand(1, L1, "unf", -2, 2);
h2 = grand(1, L2, "unf", -2, 2);
y2_fft  = lconv_fft(x2, h2);
y2_conv = conv(x2, h2);
err2 = max(abs(y2_fft - y2_conv));

mprintf("=== Exercise 7 - Test 2 (L1 = 15, L2 = 10, L = 24, FFT N = 32) ===\n");
mprintf("Length(conv) = %d, Length(lconv_fft) = %d\n", length(y2_conv), length(y2_fft));
mprintf("Max abs error = %.3e\n", err2);

//Plot comparison for Test 2 (L = 24)
f = scf(3);
clf(f);
f.figure_size = [840, 640];
n = 0:(L - 1);

subplot(2, 1, 1);
plot([-0.5, L - 0.5], [0, 0], "k-");
plot2d3(n, y2_conv);
e = gce(); e.children.foreground = color("blue"); e.children.thickness = 2;
plot(n, y2_conv, "bo");
e1 = gce(); e1.children.line_mode = "off"; e1.children.mark_mode = "on";
e1.children.mark_style = 9; e1.children.mark_size = 8;
e1.children.mark_foreground = color("blue"); e1.children.mark_background = color("white");
plot(n, y2_fft, "rx");
e2 = gce(); e2.children.line_mode = "off"; e2.children.mark_mode = "on";
e2.children.mark_style = 2; e2.children.mark_size = 7;
e2.children.mark_foreground = color("red");
xgrid();
legend([e1.children, e2.children], ["Built-in conv(x,h)", "FFT lconv_fft(x,h)"], "in_upper_right");
title("$\text{Exercise 7: Linear Convolution Verification (} L_1 = 15,\ L_2 = 10 \Rightarrow L = 24)$", "fontsize", 3);
xlabel("$n$", "fontsize", 3);
ylabel("$y(n)$", "fontsize", 3);
ax1 = gca();
ax1.data_bounds = [-0.5, min(y2_conv) - 1.5; L - 0.5, max(y2_conv) + 2.0];

subplot(2, 1, 2);
diff2 = abs(y2_fft - y2_conv);
plot([-0.5, L - 0.5], [0, 0], "k-");
plot2d3(n, diff2);
e = gce(); e.children.foreground = color("darkgreen"); e.children.thickness = 2;
plot(n, diff2, "o");
e = gce(); e.children.line_mode = "off"; e.children.mark_mode = "on";
e.children.mark_style = 9; e.children.mark_size = 6;
e.children.mark_foreground = color("darkgreen"); e.children.mark_background = color("white");
xgrid();
title("$\text{Absolute Difference } |y_{\text{FFT}}(n) - y_{\text{conv}}(n)|\ (\text{Machine Precision } \sim 10^{-15})$", "fontsize", 3);
xlabel("$n$", "fontsize", 3);
ylabel("$\text{Abs. Error}$", "fontsize", 3);
ax2 = gca();
ax2.data_bounds = [-0.5, 0; L - 0.5, max(diff2) * 1.4 + 1e-16];
ax2.margins(4) = 0.22;
