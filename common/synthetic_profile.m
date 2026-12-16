function I = synthetic_profile(cap_Ah, n_blocks)
%SYNTHETIC_PROFILE Repeating dynamic load (1 s steps), positive = discharge.
%   One 300 s block: 2C pulse, 0.5C, rest, 1C, 0.5C regen, 1.5C, rest.
%   I(1) = 0 (initial point) and a 600 s rest is appended at the end so the
%   relaxation is visible.
seg = [ 2.0 30;  0.5 90;  0 30;  1.0 60; -0.5 20;  1.5 40;  0 30 ];  % [C-rate, s]
blk = [];
for i = 1:size(seg, 1)
    blk = [blk, repmat(seg(i,1) * cap_Ah, 1, seg(i,2))]; %#ok<AGROW>
end
I = [0, repmat(blk, 1, n_blocks), zeros(1, 600)];
end
