function ok(label, cond)
%OK Cetak [PASS]/[FAIL] untuk self-test.
if all(cond(:)), s = 'PASS'; else, s = 'FAIL'; end
fprintf('[%s] %s\n', s, label);
end
