function H = num_hessian(f, b)
%NUM_HESSIAN Hessian numerik (beda pusat) dari fungsi skalar f di titik b.
b = b(:);
k = numel(b);
h = 1e-4 * max(abs(b), 1);
H = zeros(k);
f0 = f(b);
for i = 1:k
    ei = zeros(k, 1); ei(i) = h(i);
    H(i, i) = (f(b + ei) - 2 * f0 + f(b - ei)) / h(i)^2;
    for j = 1:i-1
        ej = zeros(k, 1); ej(j) = h(j);
        H(i, j) = (f(b + ei + ej) - f(b + ei - ej) ...
                 - f(b - ei + ej) + f(b - ei - ej)) / (4 * h(i) * h(j));
        H(j, i) = H(i, j);
    end
end
end
