function signal_gain = compute_signal_gain(lf_ref, lf_test)

ref_norm  = vecnorm(lf_ref,2,1);
test_norm = vecnorm(lf_test,2,1);

eps_val = 1e-12; % stability

signal_gain = 20*log10((test_norm + eps_val) ./ (ref_norm + eps_val));

end