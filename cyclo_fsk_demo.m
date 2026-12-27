% Script: cyclo_fsk_demo.m
%
% Cyclic correlation and cyclic spectrum of a binary FSK signal with
% continuous phase. No toolboxes are needed.
%
% Author: drohm
%------------------------------------------------------------------------
clear; close all; clc

N = 4096;               % number of symbols
rb = 16;                % symbol rate (Hz)
h = 1;                  % modulation index. Tone spacing is h*rb.
samples = 8;            % samples per symbol
wgnvar = 0.001;         % noise power (signal power is 1)
[x,fs] = fskgen(N,rb,h,samples,wgnvar);

M = 128;                % blocks averaged coherently
[P,f] = cyclospec_1d(fs,0,M,1,0,x);
figure
plot(f,10*log10(P)); grid on; axis tight
xlabel('Frequency (Hz)'); ylabel('dB/Hz')
title('FSK Power Spectral Density')

%-With h = 1 the signal has steady tones at +/- rb/2, so there is a strong
%-feature at alpha = rb, and the correlation doesn't die out with the lag.
ralpha_2d(x,0,rb,32,fs,1);
cyclospec_2d(fs,rb,M,1,1,x);
