function r = rmsv(x)
%RMSV Root-mean-square of a vector (no toolbox needed).
r = sqrt(mean(x(:).^2));
end
