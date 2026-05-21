% --- DETACHED ARCHITECTURE SANITY CHECK ---
n1 = 28; k1 = 24; t1 = (n1 - k1)/2;
n2 = 32; k2 = 28; t2 = (n2 - k2)/2;
gen1 = rs_gen(t1, EXP, LOG);
gen2 = rs_gen(t2, EXP, LOG);

test_msg = randi([0,255], 28, k1, 'uint8');
test_outer = zeros(28, n1, 'uint8');
for i = 1:28
    test_outer(i,:) = rs_encoder(test_msg(i,:), gen1, n1, EXP, LOG);
end
test_interleave = test_outer';
test_inner = zeros(28, n2, 'uint8');
for i = 1:28
    test_inner(i,:) = rs_encoder(test_interleave(i,:), gen2, n2, EXP, LOG);
end

% Pass through your bit conversion layers with ZERO noise
test_bits = bytes_to_bits(test_inner);
test_recovered = bits_to_bytes(test_bits, 28, n2);

% Check if the matrix survived the bit-conversion round trip
if ~isequal(test_inner, test_recovered)
    fprintf('\n!!! CRITICAL ARCHITECTURE ERROR !!!\n');
    fprintf('Your bytes_to_bits and bits_to_bytes functions are scrambling the matrix order.\n');
    fprintf('Original size: %dx%d, Recovered size: %dx%d\n', size(test_inner,1), size(test_inner,2), size(test_recovered,1), size(test_recovered,2));
    fprintf('First 3 elements of original row 1: %d %d %d\n', test_inner(1,1), test_inner(1,2), test_inner(1,3));
    fprintf('First 3 elements of recovered row 1: %d %d %d\n\n', test_recovered(1,1), test_recovered(1,2), test_recovered(1,3));
end