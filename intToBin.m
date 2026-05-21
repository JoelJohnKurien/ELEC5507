function binMatrix = intToBin(A, numBits)
% A: Matrix of unsigned integers
% numBits: Number of bits per integer (e.g., 8)

[rows, cols] = size(A);
% Initialize binary matrix with zeros
% Output size: (rows * numBits) x cols, or reshaped to [rows, cols, numBits]
binMatrix = zeros(rows, cols, numBits, 'uint8');

for bitIdx = 1:numBits
    % Extract the (bitIdx-1)-th bit
    % bit 1 is LSB (2^0), bit numBits is MSB (2^(numBits-1))
    powerOfTwo = 2^(bitIdx - 1);

    % Get the bit value: (A / 2^k) mod 2
    bits = mod(floor(A / powerOfTwo), 2);

    % Store in the corresponding layer
    binMatrix(:, :, bitIdx) = uint8(bits);
end
end