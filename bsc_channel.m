function recieve_bits = bsc_channel(txt_bits, prob)

errors = rand(size(txt_bits)) < p;
recieve_bits = bitxor(txt_bits, errors);
end