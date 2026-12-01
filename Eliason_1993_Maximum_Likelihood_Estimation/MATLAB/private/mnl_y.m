function [yvec, J, h, Y] = mnl_y(yvec)
%MNL_Y Validasi yvec (1..J) dan buat matriks indikator Y = (yvec == 1:h).
if iscategorical(yvec), yvec = double(yvec); end
yvec = double(yvec(:));
J = max(yvec);
if any(yvec ~= round(yvec)) || any(yvec < 1) || any(accumarray(yvec, 1, [J 1]) == 0)
    error('yvec harus berisi bilangan bulat 1..J dan setiap kategori harus muncul');
end
h = J - 1;
Y = double(yvec == 1:h);
end
