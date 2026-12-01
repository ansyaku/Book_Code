function e = entropy_struct(sst, sse, ssm)
%ENTROPY_STRUCT Hasil proc entropy: sst, sse, ssm, rent = ssm/sst.
e = struct('sst', sst, 'sse', sse, 'ssm', ssm, 'rent', ssm / sst);
end
