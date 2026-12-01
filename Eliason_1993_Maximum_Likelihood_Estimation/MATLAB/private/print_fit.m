function print_fit(fit)
%PRINT_FIT Cetak tabel estimasi, logLik, dan ukuran entropi.
disp(fit.table)
fprintf('logLik = %.6f\n', fit.logLik);
e = fit.entropy;
fprintf('sst = %.4f  sse = %.4f  ssm = %.4f  rent = %.4f\n\n', ...
        e.sst, e.sse, e.ssm, e.rent);
end
