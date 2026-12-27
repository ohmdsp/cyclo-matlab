function [r_alpha2d,tau,alphax] = ralpha_2d(y,fcarr,alpha,max_lag,fs,plotswitch)
%
% Cyclic autocorrelation (non-conjugate) at alpha = 0 and the first four
% multiples of a cyclic frequency. The row at alpha = 0 is the ordinary
% autocorrelation.
%
% INPUT:
% y             - input signal (complex-valued)
% fcarr         - carrier frequency of input signal (Hz). It is removed.
% alpha         - cyclic frequency step, usually the symbol rate (Hz)
% max_lag       - number of +/- time lags in correlation (samples)
% fs            - sample rate of input signal (Hz)
% plotswitch    - generate plots 1->plots on, 0->plots off
%
% OUTPUT:
% r_alpha2d     - magnitude, one row for each cyclic frequency
% tau           - lags (seconds)
% alphax        - cyclic frequencies (Hz)
%
% Author: drohm
%--------------------------------------------------------------------------

alphax = (0:4)*alpha;
for k = 1:length(alphax)
    [r,tau] = ralpha_1d(y,fcarr,alphax(k),max_lag,fs,0);
    r_alpha2d(k,:) = abs(r).'; %#ok<AGROW>
end

if plotswitch == 1
    cyclo_waterfall(tau,alphax,r_alpha2d,[0.6443 0.8157 0.9482])
    xlabel('\tau (s)'); ylabel('\alpha (Hz)')
    title('2-D Cyclic Correlation')
end
