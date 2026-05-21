function interleaved = block_interleave(data, rows, cols)

mat = reshape(data, cols, rows)';
interleaved = reshape(mat', 1, []);
end

