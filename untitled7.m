% 1. Setup the data
original_matrix = uint8([1, 5; 255, 128]);

% 2. Convert to Binary Matrix (3D: 2x2x8)
binary_matrix = zeros([size(original_matrix), 8], 'logical');
for bit = 1:8
    binary_matrix(:,:,9-bit) = bitget(original_matrix, bit);
end

% 3. Convert back to uint8 Matrix
recovered_matrix = zeros(size(original_matrix), 'uint8');
for bit = 1:8
    recovered_matrix = bitset(recovered_matrix, bit, binary_matrix(:,:,9-bit));
end

% --- THE TESTS ---

fprintf('--- Verification Results ---\n\n');

% Test A: Check if values and sizes are identical
if isequal(original_matrix, recovered_matrix)
    fprintf('✅ SUCCESS: The recovered matrix perfectly matches the original!\n');
else
    fprintf('❌ FAILURE: The recovered matrix does not match.\n');
end

% Test B: Check the class/type
fprintf('Original type:  %s\n', class(original_matrix));
fprintf('Recovered type: %s\n\n', class(recovered_matrix));

% Test C: Visual Inspection
disp('Original Matrix:');
disp(original_matrix);

disp('Recovered Matrix:');
disp(recovered_matrix);