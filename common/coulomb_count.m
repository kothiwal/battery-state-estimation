function soc = coulomb_count(I, dt, cap_Ah, soc0)
%COULOMB_COUNT Open-loop SoC from measured current (same index convention).
dQ = dt*I(:).'/(3600*cap_Ah);
dQ(1) = 0;
soc = soc0 - cumsum(dQ);
end
