function tr = simulate_cell(p, I, dt, soc0, thermal, Tamb)
%SIMULATE_CELL "Plant" used as ground truth: 2RC equivalent circuit,
%   optional two-node (core/surface) thermal model.
%
%   Convention: I(k) is the current applied during the interval (k-1, k];
%   all quantities at index k are evaluated at the END of that interval.
%   The RC branches use the exact zero-order-hold discretization.
%
%   p fields: R0 R1 C1 R2 C2 Q_Ah ocv   (+ aR dUdT Cc Cs Rc Ru if thermal)
if nargin < 5, thermal = false; end
if nargin < 6, Tamb = 25; end
N = numel(I);
soc = zeros(1,N); v1 = zeros(1,N); v2 = zeros(1,N); V = zeros(1,N);
Tc = Tamb*ones(1,N); Ts = Tamb*ones(1,N);
soc(1) = soc0;
a1 = exp(-dt/(p.R1*p.C1));  a2 = exp(-dt/(p.R2*p.C2));
V(1) = eval_ocv(p.ocv, soc0);
for k = 2:N
    Ik = I(k);
    R0T = r0_at(p, Tc(k-1), thermal);
    v1(k)  = a1*v1(k-1) + p.R1*(1-a1)*Ik;
    v2(k)  = a2*v2(k-1) + p.R2*(1-a2)*Ik;
    soc(k) = soc(k-1) - dt*Ik/(3600*p.Q_Ah);
    if thermal
        Qgen  = Ik*(R0T*Ik + v1(k-1) + v2(k-1));     % irreversible heat [W]
        Tc(k) = Tc(k-1) + dt*(Qgen - (Tc(k-1)-Ts(k-1))/p.Rc)/p.Cc;
        Ts(k) = Ts(k-1) + dt*((Tc(k-1)-Ts(k-1))/p.Rc - (Ts(k-1)-Tamb)/p.Ru)/p.Cs;
    end
    R0T = r0_at(p, Tc(k), thermal);
    V(k) = eval_ocv(p.ocv, soc(k)) - R0T*Ik - v1(k) - v2(k);
    if thermal, V(k) = V(k) + p.dUdT*(Tc(k)-25); end
end
tr = struct('soc',soc,'v1',v1,'v2',v2,'V',V,'Tc',Tc,'Ts',Ts);
end

function r = r0_at(p, T, thermal)
if thermal, r = p.R0*(1 + p.aR*(T-25)); else, r = p.R0; end
end
