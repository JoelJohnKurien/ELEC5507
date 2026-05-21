function uint8_matrix = bits_to_bytes(binary_matrix)
    rows = size(binary_matrix, 1);
    cols = size(binary_matrix, 2);
    uint8_matrix = zeros([rows, cols], 'uint8');
    for bit = 1:8
        uint8_matrix = bitset(uint8_matrix, bit, binary_matrix(:,:,9-bit));
    end
end