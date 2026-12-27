function [sigout,fs] = fskgen(N,rb,h,samples,wgnvar)
%
% Generate a binary FSK signal with continuous phase, in white Gaussian
% noise. The signal power is 1. No toolboxes are needed.
%
% INPUT:
% N             - number of symbols
% rb            - symbol rate (Hz)
% h             - modulation index, the tone spacing divided by rb
% samples       - samples per symbol
% wgnvar        - variance (power) of the complex noise
%
% OUTPUT:
% sigout        - output signal (complex, 1 x N*samples)
% fs            - sample rate (Hz)
%
% Author: drohm
%--------------------------------------------------------------------------

fs = rb*samples;
symb = 2*(rand(1,N) > 0.5) - 1;
freq = kron(symb,ones(1,samples))*h*rb/2;       % frequency at each sample
phase = 2*pi*[0 cumsum(freq(1:end-1))]/fs;
sigout = exp(1i*phase) + ...
         sqrt(wgnvar/2)*(randn(1,N*samples) + 1i*randn(1,N*samples));
