function deinterleaved = block_deinterleave(data, rows, cols)

mat = reshape(data, cols, rows)';
deinterleaved = reshape(mat', 1, []);
end