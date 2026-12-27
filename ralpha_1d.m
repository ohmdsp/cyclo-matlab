function [r_alpha1d,tau] = ralpha_1d(y,fcarr,alpha,max_lag,fs,plotswitch)
%
% Cyclic autocorrelation at one cyclic frequency (non-conjugate).
%
%   R(tau) = average of  y(t + tau/2) * conj( y(t - tau/2) ) * exp(-j*2*pi*alpha*t)
%
% This is the ordinary cross correlation of y shifted down by alpha/2 with y
% shifted up by alpha/2.
%
% INPUT:
% y             - input signal (complex-valued)
% fcarr         - carrier frequency of input signal (Hz). It is removed.
% alpha         - cyclic frequency (Hz)
% max_lag       - number of +/- time lags in correlation (samples)
% fs            - sample rate of input signal (Hz)
% plotswitch    - generate plots 1->plots on, 0->plots off
%
% OUTPUT:
% r_alpha1d     - complex cyclic autocorrelation
% tau           - lags (seconds)
%
% Author: drohm
%--------------------------------------------------------------------------

y = y(:);
ydn = freq_shift(-alpha/2,fcarr,y,fs);
yup = freq_shift( alpha/2,fcarr,y,fs);
r_alpha1d = correlation_sequence(max_lag,'biased',ydn,yup);
tau = (-max_lag:max_lag)/fs;

if plotswitch == 1
    figure
    plot(tau,abs(r_alpha1d)); grid on; axis tight
    xlabel('\tau (s)'); ylabel('Magnitude')
    title(sprintf('Cyclic Autocorrelation at \\alpha = %g Hz',alpha))
end
