function P = mnl_prob(b, x)
%MNL_PROB Probabilitas prediksi n x J (kolom terakhir = kategori acuan).
x  = double(x);
bm = reshape(b, size(x, 2), []);
E  = exp(x * bm);
P  = E ./ (1 + sum(E, 2));
P  = [P, 1 - sum(P, 2)];
end
