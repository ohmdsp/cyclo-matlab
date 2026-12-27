% Script: cyclo_overlap_demo.m
%
% Two BPSK signals on the same frequency at the same time, in noise. The
% spectrum shows one hump. The cyclic frequencies separate them.
%
% Author: drohm
%------------------------------------------------------------------------
clear; close all; clc

fs = 1024;
T = 40;                                 % seconds
xa = bpskgen(T*128,T,0,8,0,0);          % 128 symbols per second
xb = bpskgen(T*102.4,T,0,10,0,0);       % 102.4 symbols per second
n = min(length(xa),length(xb));
snr_db = -10;                           % each signal, over the sample rate
pn = 10^(-snr_db/10);
x = xa(1:n) + xb(1:n) + sqrt(pn/2)*(randn(1,n) + 1i*randn(1,n));

%-Look for the symbol rates without knowing them
M = 512;                                % blocks averaged
alphas = 95:fs/n/2:135;                 % steps of half the resolution
cyclo_search(fs,alphas,M,1,x);

%-Each symbol rate shows only its own signal
[P,f]  = cyclospec_1d(fs,0,M,1,0,x);
[Sa,~] = cyclospec_1d(fs,128,M,1,0,x);
[Sb,~] = cyclospec_1d(fs,102.4,M,1,0,x);
figure
subplot(3,1,1); plot(f,P);  grid on; axis tight; ylabel('\alpha = 0')
subplot(3,1,2); plot(f,Sa); grid on; axis tight; ylabel('\alpha = 128 Hz')
subplot(3,1,3); plot(f,Sb); grid on; axis tight; ylabel('\alpha = 102.4 Hz')
xlabel('Frequency (Hz)')
