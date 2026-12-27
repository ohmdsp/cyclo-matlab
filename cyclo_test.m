% Script: cyclo_test.m
%
% Checks the functions against answers that can be worked out by hand.
%
% Author: drohm
%------------------------------------------------------------------------
clear; close all
rand('seed',1); randn('seed',1);        %#ok<RAND>
ok = @(name,err,tol) fprintf('%-52s error %8.5f  %s\n',name,err, ...
                             char(('PASS'*(err<=tol) + 'FAIL'*(err>tol))));
sps = 8;  T = 256;
[x,fs,rb] = bpskgen(T*128,T,0,sps,0,0);
n = 0:sps-1;

%-Frequency shift goes the right way
t = freq_shift(100,0,ones(1,1024),1024);
[~,i] = max(abs(fft(t)));
ok('freq_shift moves 0 to 100 Hz',abs(i-1-100),0)

%-alpha = 0 is the power spectral density: area = power
S = scf_tsm(fs,0,512,4096,x);
ok('Area of the spectrum is the signal power',abs(sum(real(S))*fs/4096-1),0.01)

%-Cyclic autocorrelation of rectangular BPSK. At lag k the product is 1 for
%-the last sps-k samples of each symbol and random for the rest.
r = ralpha_2d(x,0,rb,8,fs,0);
want = zeros(5,17);
for m = 0:4
    for k = -8:8
        a = abs(k);
        want(m+1,k+9) = abs(sum(exp(-1i*2*pi*m*(a:sps-1)/sps)))/sps;
    end
end
ok('Cyclic autocorrelation matches the formula',max(abs(r(:)-want(:))),0.02)

%-Spectral correlation of rectangular BPSK: |Q(f+a/2) Q(f-a/2)| / T0
Q = @(f) exp(-1i*2*pi*f(:)*n/fs)*ones(sps,1)/fs;
err = 0;
[S2,f] = cyclospec_2d(fs,rb,512,1,0,x);
for m = 0:4
    a = m*rb;
    w = abs(Q(f+a/2).*Q(f-a/2)).'*rb;
    w(abs(f) > (fs-a)/2) = 0;
    err = max(err,max(abs(S2(m+1,:)-w))*rb);
end
ok('Cyclic spectrum matches the formula',err,0.15)

%-The two are a Fourier transform pair, including the phase
[S,f] = scf_tsm(fs,rb,64,4096,x);
r1 = ralpha_1d(x,0,rb,4,fs,0);
r2 = S*exp(1i*2*pi*f.'*(-4:4)/fs)*fs/length(S);
ok('Correlation and spectrum are a Fourier pair',max(abs(r1.'-r2)),0.02)

%-Block length shouldn't matter, even with part symbols in a block
p = zeros(1,3);  M = [500 777 1003];
for k = 1:3, p(k) = max(cyclospec_1d(fs,rb,M(k),1,0,x)); end
ok('Feature does not depend on the block length',max(p)/min(p)-1,0.1)

%-Magnitude averaging uses all the records
x2 = x; x2(1:end/2) = 0;
d = max(cyclospec_1d(fs,rb,128,2,0,x2))/max(cyclospec_1d(fs,rb,128,2,0,x));
ok('Half the signal gives half the feature',abs(d-0.5),0.05)

%-Time smoothing and frequency smoothing agree
[St,ft] = cyclodetect_ts(fs,rb,1024,0,x);
[Sf,~]  = cyclodetect_fs(fs,rb,1024,0,x);
mid = abs(ft) < 300;
e = sqrt(mean(abs(St(mid)-Sf(mid)).^2)/mean(abs(St(mid)).^2));
ok('Time and frequency smoothing agree',e,0.15)

%-Noise has no features
w = (randn(1,65536) + 1i*randn(1,65536))/sqrt(2);
[c,f] = cyclo_coherence_1d(1024,128,256,0,w);
c = abs(c(f > -400 & f < 400));
ok('Noise coherence is close to zero',mean(c),1.2/sqrt(256))

%-BPSK has a conjugate feature at twice the carrier. QPSK doesn't.
fc = 100;
b = bpskgen(8192,64,fc,sps,0.1,0);
q = (bpskgen(8192,64,fc,sps,0.1,0) + 1i*bpskgen(8192,64,fc,sps,0.1,0))/sqrt(2);
cb = max(abs(cyclo_coherence_1d(fs,2*fc,256,0,b,conj(b))));
cq = max(abs(cyclo_coherence_1d(fs,2*fc,256,0,q,conj(q))));
ok('BPSK conjugate feature at 2*fc is strong',1-cb,0.05)
ok('QPSK has none',cq,0.3)

%-Pulse shaping: signal power is still 1, and there is only one harmonic
s = bpskgen(8192,64,0,sps,0,0,0.35);
ok('Shaped BPSK has power 1',abs(mean(abs(s).^2)-1),0.03)
r = ralpha_2d(s,0,rb,8,fs,0);
ok('Shaped BPSK has nothing at 2*rb',max(r(3,:)),0.01)
