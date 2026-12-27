% Script: cyclo_bpsk_demo.m
%
% The basic tools of cyclostationary processing, shown with a BPSK signal.
%
% Author: drohm
%------------------------------------------------------------------------
clear; close all; clc

%-Simulated BPSK signal in noise
N = 4096;               % number of symbols
lmess = 32;             % time duration of signal (seconds)
fcarr = 100;            % carrier frequency (Hz)
samples = 16;           % samples per symbol
wgnvar = 0.1;           % noise power (signal power is 1)
[x,fs,rb] = bpskgen(N,lmess,fcarr,samples,wgnvar,1);

%-The delay product has a spectral line at the symbol rate. The delay
%-matters. With rectangular pulses, there is no line for a delay of zero or
%-of a whole symbol. Half a symbol gives the strongest line.
z = x(1+samples/2:end).*conj(x(1:end-samples/2));
Z = fftshift(abs(fft(z)))/length(z);
fz = (0:length(z)-1)*fs/length(z) - fs/2;
figure
plot(fz,Z); xlim([0 fs/2]); grid on
xlabel('Frequency (Hz)'); ylabel('Magnitude')
title('Spectrum of the Delay Product')

%-Cyclic autocorrelation
max_lag = 32;                               % time lags (samples)
ralpha_2d(x,fcarr,rb,max_lag,fs,1);         % several cyclic frequencies
ralpha_1d(x,fcarr,rb,max_lag,fs,1);         % the symbol rate only

%-Spectral correlation ("cyclic spectrum")
M = 512;                % blocks averaged coherently
L = 1;                  % records averaged by magnitude
cyclospec_2d(fs,rb,M,L,1,x);                % several cyclic frequencies
cyclospec_1d(fs,rb,M,L,1,x);                % the symbol rate only

%-Spectral coherence
cyclo_coherence_2d(fs,rb,M,1,x);
cyclo_coherence_1d(fs,rb,M,1,x);

%-Conjugate cyclic spectrum, at twice the carrier. Use conj(x) for y.
cyclospec_1d(fs,2*fcarr,M,L,1,x,conj(x));
