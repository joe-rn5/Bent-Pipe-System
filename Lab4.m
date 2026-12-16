
clear; clc; close all;
rng(1);

%% 1. PARAMETERS
orbit = upper(ask('Orbit (LEO/MEO/GEO)', 'GEO'));

switch orbit
    case 'LEO'
        h = ask('Altitude [km]', 1000);
    case 'MEO'
        h = ask('Altitude [km]', 10000);
    case 'GEO'
        h = ask('Altitude [km]', 35786);
    otherwise
        error('Invalid orbit.');
end

lat = ask('Ground station latitude [deg]', 30);
dLon = ask('Relative longitude [deg]', 10);

band = upper(ask('Band (L/S/KU/KA)', 'KU'));

switch band
    case 'L'
        fUp = 1.6265e9;
        fDn = 1.5255e9;
    case 'S'
        fUp = 2.025e9;
        fDn = 2.200e9;
    case 'KU'
        fUp = 14.25e9;
        fDn = 12.25e9;
    case 'KA'
        fUp = 29.5e9;
        fDn = 27.5e9;
    otherwise
        error('Invalid band.');
end

PtGS = ask('Earth station Tx power [W]', 50);
PtSat = ask('Satellite Tx power [W]', 10);

DGS = ask('Earth station antenna diameter [m]', 1.2);
DSat = ask('Satellite antenna diameter [m]', 0.5);

TsysSat = ask('Satellite Rx temperature [K]', 500);
TsysGS = ask('Ground Rx temperature [K]', 150);

B = ask('Bandwidth [Hz]', 36e6);
Rb = ask('Bit rate [bps]', 30e6);

modType = upper(ask('Modulation (QPSK/8PSK/16QAM)', '16QAM'));

eta = 0.6;
lossUp = 2;
lossDn = 2;

kB = 1.380649e-23;
aE = 6378;
c = 3e8;


%% 2. ORBITAL GEOMETRY
satLat = 0;

theta = acosd( ...
    sind(lat)*sind(satLat) + ...
    cosd(lat)*cosd(satLat)*cosd(dLon));

R_km = sqrt( ...
    aE^2 + (h+aE)^2 - ...
    2*(h+aE)*aE*cosd(theta));

R = R_km*1000;


%% 3. LINK BUDGET
gain = @(D,f) 10*log10(eta*(pi*D*f/c)^2);
fspl = @(f) 20*log10(f) + 20*log10(R) - 147.6;
noise = @(T) 10*log10(kB*T*B);

% Uplink
GtUp = gain(DGS,fUp);
GrUp = gain(DSat,fUp);

PrUp = 10*log10(PtGS) + GtUp + GrUp ...
    - fspl(fUp) - lossUp;

CNUp = PrUp - noise(TsysSat);

% Downlink
GtDn = gain(DSat,fDn);
GrDn = gain(DGS,fDn);

PrDn = 10*log10(PtSat) + GtDn + GrDn ...
    - fspl(fDn) - lossDn;

CNDn = PrDn - noise(TsysGS);


%% 4. SYSTEM PERFORMANCE
CN = 1/(1/10^(CNUp/10) + 1/10^(CNDn/10));
CN_dB = 10*log10(CN);

EbN0_op = CN_dB + 10*log10(B/Rb);

Q = @(x) 0.5*erfc(x/sqrt(2));


%% 5. MODULATION
switch modType

    case 'QPSK'
        k = 2;

        C = [ ...
            1+1j;
            -1+1j;
            1-1j;
            -1-1j] / sqrt(2);

        berTheory = @(e) Q(sqrt(2*e));

    case '8PSK'
        k = 3;

        d = (0:7).';
        gray = bitxor(d,bitshift(d,-1));

        C = exp(1j*2*pi*gray/8);

        berTheory = @(e) ...
            (2/3)*Q(sqrt(6*e)*sin(pi/8));

    case '16QAM'
        k = 4;

        d = (0:15).';

        i = floor(d/4);
        q = mod(d,4);

        iGray = bitxor(i,bitshift(i,-1));
        qGray = bitxor(q,bitshift(q,-1));

        levels = [-3;-1;3;1];

        C = (levels(iGray+1) + ...
            1j*levels(qGray+1))/sqrt(10);

        berTheory = @(e) ...
            0.75*Q(sqrt(0.8*e));

    otherwise
        error('Invalid modulation.');
end


%% 6. BER SIMULATION
N = 200000;
bits = randi([0 1],N,1);

EbN0_dB = 0:0.5:30;
berSim = zeros(size(EbN0_dB));

for n = 1:length(EbN0_dB)
    berSim(n) = simulate_ber( ...
        bits,C,k,EbN0_dB(n));
end

berTheoryCurve = berTheory( ...
    10.^(EbN0_dB/10));

berSim_op = simulate_ber( ...
    bits,C,k,EbN0_op);

berTheory_op = berTheory( ...
    10^(EbN0_op/10));


%% 7. DISPLAY RESULTS
fprintf('\n========== %s | %s | %s ==========\n', ...
    orbit,band,modType);

fprintf('Central angle : %.2f deg\n',theta);
fprintf('Slant range            : %.2f km\n',R_km);

fprintf('\n                     Uplink      Downlink\n');

fprintf('Frequency GHz : %.3f                %.3f\n', ...
    fUp/1e9,fDn/1e9);

fprintf('Tx gain dBi            : %.2f      %.2f\n', ...
    GtUp,GtDn);

fprintf('Rx gain dBi            : %.2f      %.2f\n', ...
    GrUp,GrDn);

fprintf('FSPL dB       : %.2f               %.2f\n', ...
    fspl(fUp),fspl(fDn));

fprintf('Pr dBW                 : %.2f      %.2f\n', ...
    PrUp,PrDn);

fprintf('Noise dBW     : %.2f      %.2f\n', ...
    noise(TsysSat),noise(TsysGS));

fprintf('C/N dB                 : %.2f      %.2f\n', ...
    CNUp,CNDn);

fprintf('\nTotal C/N             : %.2f dB\n',CN_dB);
fprintf('Operating Eb/N0: %.2f dB\n',EbN0_op);
fprintf('Theoretical BER: %.3e\n',berTheory_op);
fprintf('Simulated BER           : %.3e\n',berSim_op);


%% 8. BER PLOT
berPlot = berSim;
berPlot(berPlot == 0) = NaN;

figure;

semilogy(EbN0_dB,berTheoryCurve,'b-','LineWidth',1.5);
hold on;

semilogy(EbN0_dB,berPlot,'ko');

semilogy(EbN0_op,berTheory_op, ...
    'rs','MarkerSize',8,'LineWidth',2);

if berSim_op > 0
    semilogy(EbN0_op,berSim_op, ...
        'g^','MarkerSize',8,'LineWidth',2);
end

grid on;

xlabel('E_b/N_0 (dB)');
ylabel('BER');

title(sprintf('%s - %s Band - %s', ...
    modType,band,orbit));

legend('Theoretical BER', ...
       'Simulated BER', ...
       'Operating Point (Theory)', ...
       'Operating Point (Simulation)', ...
       'Location','southwest');

xlim([0 30]);
ylim([1e-7 1]);


%% LOCAL FUNCTIONS

function ber = simulate_ber(bits,C,k,EbN0_dB)

    N = length(bits);

    pad = mod(-N,k);
    bits = [bits; zeros(pad,1)];

    nSym = length(bits)/k;

    % Bits -> symbol index
    idx = reshape(bits,k,nSym).' * ...
        2.^(k-1:-1:0).';

    tx = C(idx+1);

    % AWGN
    N0 = 1/(k*10^(EbN0_dB/10));

    rx = tx + sqrt(N0/2) * ...
        (randn(nSym,1) + 1j*randn(nSym,1));

    % Minimum-distance detection
    [~,hat] = min(abs(rx-C.').^2,[],2);

    % Symbol index -> bits
    rxBits = reshape( ...
        mod(floor((hat-1)./2.^(k-1:-1:0)),2).' ...
        ,[],1);

    ber = sum(rxBits(1:N) ~= bits(1:N))/N;

end


function v = ask(msg,default)

    if isnumeric(default)
        prompt = sprintf('%s [%g]: ',msg,default);
    else
        prompt = sprintf('%s [%s]: ',msg,default);
    end

    s = input(prompt,'s');

    if isempty(s)
        v = default;
    else
        v = str2double(s);

        if isnan(v)
            v = s;
        end
    end

end
