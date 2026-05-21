function intMatrix = binToInt(binMatrix)
% binMatrix: 3D array of size [rows, cols, numBits]
% Assumes LSB is at index 1, MSB at index numBits

[rows, cols, numBits] = size(binMatrix);
intMatrix = zeros(rows, cols, 'uint32'); % Use uint32 to prevent overflow during sum

for bitIdx = 1:numBits
    % Calculate 2^(bitIdx-1)
    weight = 2^(numBits - bitIdx);

    % Add the weighted bit value to the result
    intMatrix = intMatrix + uint32(binMatrix(:, :, bitIdx)) * weight;
end
intMatrix = uint8(intMatrix);
end   