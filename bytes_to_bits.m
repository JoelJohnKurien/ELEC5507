
function binary_matrix = bytes_to_bits(uint8_matrix)
    [rows, cols] = size(uint8_matrix);
    binary_matrix = zeros([rows, cols, 8], 'logical');
    for bit = 1:8
        binary_matrix(:,:,9-bit) = bitget(uint8_matrix, bit);
    end
end
