function E = apply_pq_to_params(root, E)
%APPLY_PQ_TO_PARAMS  Use the Simulink charger models' efficiency and
%   displacement power factor in the Monte Carlo (consistency between
%   Phase 5 and Phase 4). Lead-acid <-> charger A, Li-ion <-> charger B.
f = fullfile(root, 'results', 'pq_harmonic_ratios.mat');
if exist(f, 'file')
    H = load(f);
    E.etaCh_LA = H.harm.etaA; E.etaCh_LI = H.harm.etaB;
    E.DPF_LA = H.harm.DPF_A;  E.DPF_LI = H.harm.DPF_B;
else
    warning('apply_pq_to_params:missing', 'PQ results not found; default charger parameters used.');
end
end
