function main_RIS_6G_Blockage_PhaseQuantization_Modified()
clc;
clearvars;
close all;

%% ================================================================
%  Performance Evaluation of RIS-Assisted Candidate 6G Wireless Links
%  Under Blockage and Phase-Quantization Constraints
%
%  Modified version includes:
%  1) Direct link vs RIS-assisted link
%  2) Blocked vs non-blocked direct channel
%  3) Different RIS element numbers
%  4) Ideal, 1-bit, 2-bit, and 3-bit RIS phase control
%  5) BER, SNR gain, spectral efficiency, EVM, received power,
%     outage probability
%  6) BER floor for correct plotting/reporting
%  7) Phase-quantization loss
%  8) Summary tables at 10, 12, and 20 dB
%  9) RIS path attenuation sensitivity test
%
%  The code is self-contained and does not require qammod/qamdemod.
%  Modulation: Gray-coded QPSK
% ================================================================

rng(42);

%% ===================== Simulation Parameters =====================

M = 4;
bitsPerSymbol = log2(M);

% For publication-quality results, use larger values.
% If your PC is slow, reduce numSymbols to 5000 and numMC to 50.
numSymbols = 2e4;
numBits = numSymbols * bitsPerSymbol;
numMC = 100;

SNRdB = 0:2:30;
SNRlin = 10.^(SNRdB/10);

NrisList = [16 32 64 128 256];
numN = length(NrisList);

% Inf means ideal continuous phase control.
phaseBitsList = [Inf 1 2 3];
phaseLabels = {'Ideal', '1-bit', '2-bit', '3-bit'};
numB = length(phaseBitsList);
idealIndex = 1;

blockageLabels = {'Non-blocked', 'Blocked'};

% rho = 1    : non-blocked direct link
% rho = 0.01 : blocked direct link, equivalent to 20 dB power attenuation
rhoDirectList = [1 0.01];
numBlock = length(rhoDirectList);

Pt = 1;

% Normalized large-scale gains.
betaD = 1.0;
betaTR = 1.0;
betaRU = 1.0;

% Main RIS-path attenuation factor.
% This controls the strength of the cascaded RIS path.
betaRIS = 0.20;

% Channel model: 'Rayleigh' or 'Rician'
channelMode = 'Rayleigh';
ricianK_dB = 6;

gammaThreshold_dB = 5;
gammaThreshold = 10^(gammaThreshold_dB/10);

directUsabilityThreshold = 1e-4;
epsVal = 1e-12;

% BER floor used only for plotting and reporting when no errors occur.
BER_Floor = 1/(numMC*numBits);
Outage_Floor = 1/numMC;
% Optional sensitivity test for betaRIS.
runBetaRISSensitivity = true;
betaRISListSensitivity = [0.02 0.05 0.10 0.20];

resultFolder = 'RIS_6G_Results_Modified';
if ~exist(resultFolder, 'dir')
    mkdir(resultFolder);
end

%% ===================== Result Storage =====================

BER_Direct = zeros(numBlock, length(SNRdB));
BER_Direct_Display = zeros(numBlock, length(SNRdB));
SNR_Direct_dB = zeros(numBlock, length(SNRdB));
SE_Direct = zeros(numBlock, length(SNRdB));
EVM_Direct = zeros(numBlock, length(SNRdB));
Pr_Direct_dB = zeros(numBlock, length(SNRdB));
Outage_Direct = zeros(numBlock, length(SNRdB));

BER_RIS = zeros(numBlock, numN, numB, length(SNRdB));
BER_RIS_Display = zeros(numBlock, numN, numB, length(SNRdB));
SNR_RIS_dB = zeros(numBlock, numN, numB, length(SNRdB));
SNRGain_RIS_dB = zeros(numBlock, numN, numB, length(SNRdB));
SE_RIS = zeros(numBlock, numN, numB, length(SNRdB));
EVM_RIS = zeros(numBlock, numN, numB, length(SNRdB));
Pr_RIS_dB = zeros(numBlock, numN, numB, length(SNRdB));
Outage_RIS = zeros(numBlock, numN, numB, length(SNRdB));

QuantizationLoss_dB = zeros(numBlock, numN, numB, length(SNRdB));

%% ===================== Main Simulation Loop =====================

fprintf('Starting RIS-assisted candidate 6G link simulation...\n');
fprintf('Monte Carlo trials: %d\n', numMC);
fprintf('Symbols per trial : %d\n', numSymbols);
fprintf('Bits per scenario : %d\n', numMC*numBits);
fprintf('BER floor         : %.3e\n', BER_Floor);
fprintf('SNR range         : %d to %d dB\n', SNRdB(1), SNRdB(end));
fprintf('---------------------------------------------------------\n');

maxNris = max(NrisList);

for iblock = 1:numBlock

    rhoDirect = rhoDirectList(iblock);
    blockageName = blockageLabels{iblock};

    fprintf('Blockage condition: %s\n', blockageName);

    for isnr = 1:length(SNRdB)

        noiseVariance = Pt / SNRlin(isnr);

        directErrorTotal = 0;
        totalBitsDirect = 0;

        snrDirectMC = zeros(numMC, 1);
        seDirectMC = zeros(numMC, 1);
        evmDirectMC = zeros(numMC, 1);
        prDirectMC = zeros(numMC, 1);
        outageDirectMC = zeros(numMC, 1);

        risErrorTotal = zeros(numN, numB);

        snrRIS_MC = zeros(numN, numB, numMC);
        seRIS_MC = zeros(numN, numB, numMC);
        evmRIS_MC = zeros(numN, numB, numMC);
        prRIS_MC = zeros(numN, numB, numMC);
        outageRIS_MC = zeros(numN, numB, numMC);

        for imc = 1:numMC

            %% Transmitter
            txBits = randi([0 1], numBits, 1);
            txSymbols = qpskModulator(txBits);

            %% Channels
            hD = sqrt(betaD) * generateFlatFadingChannel(1, channelMode, ricianK_dB);
            hD_blocked = sqrt(rhoDirect) * hD;

            hTR_all = sqrt(betaTR) * generateFlatFadingChannel(maxNris, channelMode, ricianK_dB);
            hRU_all = sqrt(betaRU) * generateFlatFadingChannel(maxNris, channelMode, ricianK_dB);

            %% AWGN
            noise = sqrt(noiseVariance/2) * ...
                (randn(numSymbols,1) + 1j*randn(numSymbols,1));

            %% Direct Link
            yDirect = hD_blocked .* txSymbols + noise;

            hD_safe = hD_blocked;
            if abs(hD_safe) < epsVal
                hD_safe = epsVal;
            end

            xHatDirect = yDirect ./ hD_safe;
            rxBitsDirect = qpskDemodulator(xHatDirect);

            directErrorTotal = directErrorTotal + sum(txBits ~= rxBitsDirect);
            totalBitsDirect = totalBitsDirect + numBits;

            gammaDirect = Pt * abs(hD_blocked)^2 / noiseVariance;
            prDirect = Pt * abs(hD_blocked)^2;

            snrDirectMC(imc) = gammaDirect;
            seDirectMC(imc) = log2(1 + gammaDirect);
            evmDirectMC(imc) = computeEVM(txSymbols, xHatDirect);
            prDirectMC(imc) = prDirect;
            outageDirectMC(imc) = double(gammaDirect < gammaThreshold);

            %% RIS-Assisted Link
            for in = 1:numN

                Nris = NrisList(in);

                hTR = hTR_all(1:Nris);
                hRU = hRU_all(1:Nris);

                cascadedChannel = hRU .* hTR;

                for ip = 1:numB

                    phaseBits = phaseBitsList(ip);

                    phiRIS = designRISPhase( ...
                        hD_blocked, ...
                        cascadedChannel, ...
                        phaseBits, ...
                        directUsabilityThreshold);

                    % The normalization by sqrt(Nris) keeps the link-level
                    % model conservative and avoids unrealistically excessive
                    % gain, while still preserving RIS element-scaling behavior.
                    hRIS = sqrt(betaRIS) * sum(cascadedChannel .* phiRIS) / sqrt(Nris);

                    hEq = hD_blocked + hRIS;

                    hEq_safe = hEq;
                    if abs(hEq_safe) < epsVal
                        hEq_safe = epsVal;
                    end

                    yRIS = hEq .* txSymbols + noise;
                    xHatRIS = yRIS ./ hEq_safe;
                    rxBitsRIS = qpskDemodulator(xHatRIS);

                    risErrorTotal(in, ip) = risErrorTotal(in, ip) + ...
                        sum(txBits ~= rxBitsRIS);

                    gammaRIS = Pt * abs(hEq)^2 / noiseVariance;
                    prRIS = Pt * abs(hEq)^2;

                    snrRIS_MC(in, ip, imc) = gammaRIS;
                    seRIS_MC(in, ip, imc) = log2(1 + gammaRIS);
                    evmRIS_MC(in, ip, imc) = computeEVM(txSymbols, xHatRIS);
                    prRIS_MC(in, ip, imc) = prRIS;
                    outageRIS_MC(in, ip, imc) = double(gammaRIS < gammaThreshold);

                end
            end
        end

        %% Store Direct Results
        BER_Direct(iblock, isnr) = directErrorTotal / totalBitsDirect;
        BER_Direct_Display(iblock, isnr) = ...
            max(BER_Direct(iblock, isnr), BER_Floor);

        meanGammaDirect = mean(snrDirectMC);

        SNR_Direct_dB(iblock, isnr) = 10*log10(meanGammaDirect + epsVal);
        SE_Direct(iblock, isnr) = mean(seDirectMC);
        EVM_Direct(iblock, isnr) = mean(evmDirectMC);
        Pr_Direct_dB(iblock, isnr) = 10*log10(mean(prDirectMC) + epsVal);
        Outage_Direct(iblock, isnr) = mean(outageDirectMC);

        %% Store RIS Results
        for in = 1:numN
            for ip = 1:numB

                BER_RIS(iblock, in, ip, isnr) = ...
                    risErrorTotal(in, ip) / totalBitsDirect;

                BER_RIS_Display(iblock, in, ip, isnr) = ...
                    max(BER_RIS(iblock, in, ip, isnr), BER_Floor);

                meanGammaRIS = mean(squeeze(snrRIS_MC(in, ip, :)));

                SNR_RIS_dB(iblock, in, ip, isnr) = ...
                    10*log10(meanGammaRIS + epsVal);

                SNRGain_RIS_dB(iblock, in, ip, isnr) = ...
                    10*log10((meanGammaRIS + epsVal) / ...
                    (meanGammaDirect + epsVal));

                SE_RIS(iblock, in, ip, isnr) = ...
                    mean(squeeze(seRIS_MC(in, ip, :)));

                EVM_RIS(iblock, in, ip, isnr) = ...
                    mean(squeeze(evmRIS_MC(in, ip, :)));

                Pr_RIS_dB(iblock, in, ip, isnr) = ...
                    10*log10(mean(squeeze(prRIS_MC(in, ip, :))) + epsVal);

                Outage_RIS(iblock, in, ip, isnr) = ...
                    mean(squeeze(outageRIS_MC(in, ip, :)));
            end

            % Phase-quantization loss relative to ideal continuous phase.
            idealGamma = 10^(SNR_RIS_dB(iblock, in, idealIndex, isnr)/10);

            for ip = 1:numB
                currentGamma = 10^(SNR_RIS_dB(iblock, in, ip, isnr)/10);
                QuantizationLoss_dB(iblock, in, ip, isnr) = ...
                    10*log10((idealGamma + epsVal)/(currentGamma + epsVal));
            end
        end

        fprintf('  SNR = %2d dB completed\n', SNRdB(isnr));

    end

    fprintf('---------------------------------------------------------\n');
end

fprintf('Main simulation completed successfully.\n');

%% ===================== Modified Plot Results =====================
% This section replaces the previous plotting section.
% Main improvements:
% 1) BER floor is used only for BER plots.
% 2) Outage floor is based on Monte Carlo trials, not number of bits.
% 3) Fig. 9 is replaced by phase-quantization loss bar chart.
% 4) EVM is shown using both full-scale and RIS-only zoomed figures.
% 5) Figures are more suitable for conference-paper presentation.

blockedIndex = 2;
nonBlockedIndex = 1;

selectedN = 128;
[~, selectedNIndex] = min(abs(NrisList - selectedN));

targetSNRdB = 20;
[~, targetSNRIndex] = min(abs(SNRdB - targetSNRdB));

legendRISSize = [{'Direct'}, createRISSizeLabels(NrisList)];
legendBlockedRISSize = [{'Blocked Direct'}, createRISSizeLabels(NrisList)];
legendPhase = [{'Blocked Direct'}, phaseLabels];

% Correct outage floor:
% If no outage event occurs within numMC Monte Carlo trials,
% report outage probability as below 1/numMC.
Outage_Floor = 1/numMC;

%% Figure 1: BER under non-blocked condition, ideal phase
figure;
semilogy(SNRdB, BER_Direct_Display(nonBlockedIndex,:), 'k-o', ...
    'LineWidth', 1.8, 'MarkerSize', 7);
hold on;

for in = 1:numN
    berCurvePlot = squeeze(BER_RIS_Display(nonBlockedIndex, in, idealIndex, :));
    semilogy(SNRdB, berCurvePlot, '-s', ...
        'LineWidth', 1.5, 'MarkerSize', 6);
end

grid on;
xlabel('SNR (dB)');
ylabel('Bit Error Rate');
title('BER under Non-Blocked Direct-Link Conditions');
legend(legendRISSize, 'Location', 'southwest');
ylim([BER_Floor 1]);
saveas(gcf, fullfile(resultFolder, 'Fig1_BER_NonBlocked_Ideal_Modified.png'));

%% Figure 2: BER under blocked condition, ideal phase
figure;
semilogy(SNRdB, BER_Direct_Display(blockedIndex,:), 'k-o', ...
    'LineWidth', 1.8, 'MarkerSize', 7);
hold on;

for in = 1:numN
    berCurvePlot = squeeze(BER_RIS_Display(blockedIndex, in, idealIndex, :));
    semilogy(SNRdB, berCurvePlot, '-s', ...
        'LineWidth', 1.5, 'MarkerSize', 6);
end

grid on;
xlabel('SNR (dB)');
ylabel('Bit Error Rate');
title('BER under Blocked Direct-Link Conditions');
legend(legendBlockedRISSize, 'Location', 'southwest');
ylim([BER_Floor 1]);
saveas(gcf, fullfile(resultFolder, 'Fig2_BER_Blocked_Ideal_Modified.png'));

%% Figure 3: Effect of RIS phase quantization on BER, blocked case, N = 128
figure;
semilogy(SNRdB, BER_Direct_Display(blockedIndex,:), 'k-o', ...
    'LineWidth', 1.8, 'MarkerSize', 7);
hold on;

for ip = 1:numB
    berCurvePlot = squeeze(BER_RIS_Display(blockedIndex, selectedNIndex, ip, :));
    semilogy(SNRdB, berCurvePlot, '-s', ...
        'LineWidth', 1.5, 'MarkerSize', 6);
end

grid on;
xlabel('SNR (dB)');
ylabel('Bit Error Rate');
title(sprintf('Effect of RIS Phase Quantization under Blockage, N = %d', selectedN));
legend(legendPhase, 'Location', 'southwest');
ylim([BER_Floor 1]);
saveas(gcf, fullfile(resultFolder, 'Fig3_BER_PhaseQuantization_N128_Blocked_Modified.png'));

%% Figure 4: SNR gain versus RIS elements at target SNR
figure;
hold on;

for ip = 1:numB
    gainValues = squeeze(SNRGain_RIS_dB(blockedIndex, :, ip, targetSNRIndex));
    plot(NrisList, gainValues, '-o', ...
        'LineWidth', 1.8, 'MarkerSize', 7);
end

grid on;
xlabel('Number of RIS Elements');
ylabel('Average SNR Gain over Blocked Direct Link (dB)');
title(sprintf('SNR Gain versus RIS Elements at SNR = %d dB', targetSNRdB));
legend(phaseLabels, 'Location', 'northwest');
xlim([min(NrisList)-5 max(NrisList)+20]);
saveas(gcf, fullfile(resultFolder, 'Fig4_SNRGain_vs_RIS_Size_Modified.png'));

%% Figure 5: Spectral efficiency, blocked case, N = 128
figure;
plot(SNRdB, SE_Direct(blockedIndex,:), 'k-o', ...
    'LineWidth', 1.8, 'MarkerSize', 7);
hold on;

for ip = 1:numB
    seCurve = squeeze(SE_RIS(blockedIndex, selectedNIndex, ip, :));
    plot(SNRdB, seCurve, '-s', ...
        'LineWidth', 1.5, 'MarkerSize', 6);
end

grid on;
xlabel('SNR (dB)');
ylabel('Spectral Efficiency (bits/s/Hz)');
title(sprintf('Spectral Efficiency under Blockage, N = %d', selectedN));
legend(legendPhase, 'Location', 'northwest');
saveas(gcf, fullfile(resultFolder, 'Fig5_SpectralEfficiency_Blocked_N128_Modified.png'));

%% Figure 6a: Full-scale EVM comparison, blocked case, N = 128
figure;
semilogy(SNRdB, EVM_Direct(blockedIndex,:), 'k-o', ...
    'LineWidth', 1.8, 'MarkerSize', 7);
hold on;

for ip = 1:numB
    evmCurve = squeeze(EVM_RIS(blockedIndex, selectedNIndex, ip, :));
    semilogy(SNRdB, evmCurve, '-s', ...
        'LineWidth', 1.5, 'MarkerSize', 6);
end

grid on;
xlabel('SNR (dB)');
ylabel('EVM (%)');
title(sprintf('EVM Comparison under Blockage, N = %d', selectedN));
legend(legendPhase, 'Location', 'northeast');
saveas(gcf, fullfile(resultFolder, 'Fig6a_EVM_Blocked_N128_LogScale.png'));

%% Figure 6b: RIS-only zoomed EVM comparison
figure;
hold on;

for ip = 1:numB
    evmCurve = squeeze(EVM_RIS(blockedIndex, selectedNIndex, ip, :));
    plot(SNRdB, evmCurve, '-s', ...
        'LineWidth', 1.8, 'MarkerSize', 7);
end

grid on;
xlabel('SNR (dB)');
ylabel('EVM (%)');
title(sprintf('Zoomed RIS-Assisted EVM under Blockage, N = %d', selectedN));
legend(phaseLabels, 'Location', 'northeast');
saveas(gcf, fullfile(resultFolder, 'Fig6b_EVM_RIS_Only_Zoom_N128.png'));

%% Figure 7: Outage probability under blockage
% Use Outage_Floor instead of BER_Floor.
figure;
semilogy(SNRdB, max(Outage_Direct(blockedIndex,:), Outage_Floor), ...
    'k-o', 'LineWidth', 1.8, 'MarkerSize', 7);
hold on;

for ip = 1:numB
    outageCurve = squeeze(Outage_RIS(blockedIndex, selectedNIndex, ip, :));
    semilogy(SNRdB, max(outageCurve, Outage_Floor), ...
        '-s', 'LineWidth', 1.5, 'MarkerSize', 6);
end

grid on;
xlabel('SNR (dB)');
ylabel('Outage Probability');
title(sprintf('Outage Probability under Blockage, N = %d, \\gamma_{th} = %d dB', ...
    selectedN, gammaThreshold_dB), 'Interpreter', 'tex');
legend(legendPhase, 'Location', 'southwest');
ylim([Outage_Floor 1]);
saveas(gcf, fullfile(resultFolder, 'Fig7_OutageProbability_Blocked_N128_Modified.png'));

%% Figure 8: Received power versus RIS size at target SNR
figure;
hold on;

for ip = 1:numB
    prValues = squeeze(Pr_RIS_dB(blockedIndex, :, ip, targetSNRIndex));
    plot(NrisList, prValues, '-o', ...
        'LineWidth', 1.8, 'MarkerSize', 7);
end

directPowerLine = Pr_Direct_dB(blockedIndex, targetSNRIndex) * ones(size(NrisList));
plot(NrisList, directPowerLine, 'k--', 'LineWidth', 1.8);

grid on;
xlabel('Number of RIS Elements');
ylabel('Average Received Power (normalized dB)');
title(sprintf('Received Power versus RIS Elements at SNR = %d dB', targetSNRdB));
legend({'Ideal', '1-bit', '2-bit', '3-bit', 'Blocked Direct'}, ...
    'Location', 'northwest');
xlim([min(NrisList)-5 max(NrisList)+20]);
saveas(gcf, fullfile(resultFolder, 'Fig8_ReceivedPower_vs_RIS_Size_Modified.png'));

%% Figure 9: Phase-quantization loss bar chart at target SNR
% This replaces the previous BER bar chart, because BER was already at
% the simulation floor for all RIS phase-resolution cases.
figure;

quantLossBar = squeeze(QuantizationLoss_dB(blockedIndex, selectedNIndex, :, targetSNRIndex));

bar(1:numB, quantLossBar);
grid on;
set(gca, 'XTick', 1:numB, 'XTickLabel', phaseLabels);
xlabel('RIS Phase Resolution');
ylabel('Phase-Quantization Loss (dB)');
title(sprintf('Phase-Quantization Loss, Blocked Link, N = %d, SNR = %d dB', ...
    selectedN, targetSNRdB));

saveas(gcf, fullfile(resultFolder, 'Fig9_PhaseQuantizationLoss_Bar_N128_20dB.png'));

%% Figure 10: Constellation example at selected SNR
noiseVariance = Pt / SNRlin(targetSNRIndex);

txBits = randi([0 1], numBits, 1);
txSymbols = qpskModulator(txBits);

hD = sqrt(betaD) * generateFlatFadingChannel(1, channelMode, ricianK_dB);
hD_blocked = sqrt(rhoDirectList(blockedIndex)) * hD;

hTR = sqrt(betaTR) * generateFlatFadingChannel(selectedN, channelMode, ricianK_dB);
hRU = sqrt(betaRU) * generateFlatFadingChannel(selectedN, channelMode, ricianK_dB);

cascadedChannel = hRU .* hTR;

phiRIS = designRISPhase( ...
    hD_blocked, ...
    cascadedChannel, ...
    Inf, ...
    directUsabilityThreshold);

hRIS = sqrt(betaRIS) * sum(cascadedChannel .* phiRIS) / sqrt(selectedN);
hEq = hD_blocked + hRIS;

noise = sqrt(noiseVariance/2) * ...
    (randn(numSymbols,1) + 1j*randn(numSymbols,1));

hD_safe = hD_blocked;
if abs(hD_safe) < epsVal
    hD_safe = epsVal;
end

hEq_safe = hEq;
if abs(hEq_safe) < epsVal
    hEq_safe = epsVal;
end

yDirect = hD_blocked .* txSymbols + noise;
xHatDirect = yDirect ./ hD_safe;

yRIS = hEq .* txSymbols + noise;
xHatRIS = yRIS ./ hEq_safe;

figure;

subplot(1,2,1);
plot(real(xHatDirect(1:1500)), imag(xHatDirect(1:1500)), '.', ...
    'MarkerSize', 8);
grid on;
xlabel('In-phase');
ylabel('Quadrature');
title('Blocked Direct Link');
axis square;

subplot(1,2,2);
plot(real(xHatRIS(1:1500)), imag(xHatRIS(1:1500)), '.', ...
    'MarkerSize', 8);
grid on;
xlabel('In-phase');
ylabel('Quadrature');
title(sprintf('RIS-Assisted Link, N = %d, Ideal Phase', selectedN));
axis square;

saveas(gcf, fullfile(resultFolder, 'Fig10_Constellation_Direct_vs_RIS_Modified.png'));

%% Figure 11: Phase-quantization loss versus SNR
figure;
hold on;

for ip = 2:numB
    lossCurve = squeeze(QuantizationLoss_dB(blockedIndex, selectedNIndex, ip, :));
    plot(SNRdB, lossCurve, '-o', ...
        'LineWidth', 1.8, 'MarkerSize', 7);
end

grid on;
xlabel('SNR (dB)');
ylabel('Phase-Quantization Loss (dB)');
title(sprintf('RIS Phase-Quantization Loss under Blockage, N = %d', selectedN));
legend({'1-bit', '2-bit', '3-bit'}, 'Location', 'northeast');
saveas(gcf, fullfile(resultFolder, 'Fig11_PhaseQuantizationLoss_Blocked_N128_Modified.png'));

%% Figure 12: RIS element-scaling gain relative to N = 16
figure;
hold on;

baseNIndex = 1;

for ip = 1:numB
    baseGamma = 10.^(squeeze(SNR_RIS_dB(blockedIndex, baseNIndex, ip, targetSNRIndex))/10);
    currentGamma = 10.^(squeeze(SNR_RIS_dB(blockedIndex, :, ip, targetSNRIndex))/10);
    scalingGain = 10*log10((currentGamma + epsVal)/(baseGamma + epsVal));
    plot(NrisList, scalingGain, '-o', ...
        'LineWidth', 1.8, 'MarkerSize', 7);
end

grid on;
xlabel('Number of RIS Elements');
ylabel('RIS Scaling Gain relative to N = 16 (dB)');
title(sprintf('RIS Scaling Gain under Blockage at SNR = %d dB', targetSNRdB));
legend(phaseLabels, 'Location', 'northwest');
xlim([min(NrisList)-5 max(NrisList)+20]);
saveas(gcf, fullfile(resultFolder, 'Fig12_RISScalingGain_Modified.png'));
%% ===================== Summary Tables =====================

fprintf('\n================ Summary Tables ================\n');

summarySNRList = [10 12 20];

for ss = 1:length(summarySNRList)

    currentSNR = summarySNRList(ss);
    [~, idxSNR] = min(abs(SNRdB - currentSNR));

    PhaseControl = phaseLabels.';
    BER_raw = squeeze(BER_RIS(blockedIndex, selectedNIndex, :, idxSNR));
    BER_display = squeeze(BER_RIS_Display(blockedIndex, selectedNIndex, :, idxSNR));
    SNRGain_dB = squeeze(SNRGain_RIS_dB(blockedIndex, selectedNIndex, :, idxSNR));
    SpectralEfficiency = squeeze(SE_RIS(blockedIndex, selectedNIndex, :, idxSNR));
    EVM_percent = squeeze(EVM_RIS(blockedIndex, selectedNIndex, :, idxSNR));
    ReceivedPower_dB = squeeze(Pr_RIS_dB(blockedIndex, selectedNIndex, :, idxSNR));
    OutageProbability = squeeze(Outage_RIS(blockedIndex, selectedNIndex, :, idxSNR));
    QuantizationLoss = squeeze(QuantizationLoss_dB(blockedIndex, selectedNIndex, :, idxSNR));

    Table_PhaseQuantization_SNR = table( ...
        PhaseControl, ...
        BER_raw, ...
        BER_display, ...
        SNRGain_dB, ...
        SpectralEfficiency, ...
        EVM_percent, ...
        ReceivedPower_dB, ...
        OutageProbability, ...
        QuantizationLoss);

    fprintf('\nTable: Phase Quantization Comparison, Blocked Link, N = %d, SNR = %d dB\n', ...
        selectedN, currentSNR);
    disp(Table_PhaseQuantization_SNR);

    filename = sprintf('Table_PhaseQuantization_Blocked_N%d_%ddB.csv', ...
        selectedN, currentSNR);
    writetable(Table_PhaseQuantization_SNR, fullfile(resultFolder, filename));
end

%% Table: RIS size scaling under blocked case, ideal phase, target SNR
RIS_Elements = NrisList.';
BER_Ideal_raw = squeeze(BER_RIS(blockedIndex, :, idealIndex, targetSNRIndex)).';
BER_Ideal_display = squeeze(BER_RIS_Display(blockedIndex, :, idealIndex, targetSNRIndex)).';
SNRGain_Ideal_dB = squeeze(SNRGain_RIS_dB(blockedIndex, :, idealIndex, targetSNRIndex)).';
SE_Ideal = squeeze(SE_RIS(blockedIndex, :, idealIndex, targetSNRIndex)).';
EVM_Ideal_percent = squeeze(EVM_RIS(blockedIndex, :, idealIndex, targetSNRIndex)).';
Pr_Ideal_dB = squeeze(Pr_RIS_dB(blockedIndex, :, idealIndex, targetSNRIndex)).';
Outage_Ideal = squeeze(Outage_RIS(blockedIndex, :, idealIndex, targetSNRIndex)).';

Table_RISScaling = table( ...
    RIS_Elements, ...
    BER_Ideal_raw, ...
    BER_Ideal_display, ...
    SNRGain_Ideal_dB, ...
    SE_Ideal, ...
    EVM_Ideal_percent, ...
    Pr_Ideal_dB, ...
    Outage_Ideal);

fprintf('\nTable: RIS Size Scaling, Blocked Link, Ideal Phase, SNR = %d dB\n', ...
    targetSNRdB);
disp(Table_RISScaling);

writetable(Table_RISScaling, ...
    fullfile(resultFolder, 'Table_RISScaling_Blocked_Ideal.csv'));

%% Table: Direct-link baseline at target SNR
Condition = blockageLabels.';
BER_Direct_raw = BER_Direct(:, targetSNRIndex);
BER_Direct_display = BER_Direct_Display(:, targetSNRIndex);
SNR_Direct = SNR_Direct_dB(:, targetSNRIndex);
SE_Direct_target = SE_Direct(:, targetSNRIndex);
EVM_Direct_target = EVM_Direct(:, targetSNRIndex);
Pr_Direct_target = Pr_Direct_dB(:, targetSNRIndex);
Outage_Direct_target = Outage_Direct(:, targetSNRIndex);

Table_DirectBaseline = table( ...
    Condition, ...
    BER_Direct_raw, ...
    BER_Direct_display, ...
    SNR_Direct, ...
    SE_Direct_target, ...
    EVM_Direct_target, ...
    Pr_Direct_target, ...
    Outage_Direct_target);

fprintf('\nTable: Direct-Link Baseline, SNR = %d dB\n', targetSNRdB);
disp(Table_DirectBaseline);

writetable(Table_DirectBaseline, ...
    fullfile(resultFolder, 'Table_DirectBaseline.csv'));

%% ===================== Optional betaRIS Sensitivity Test =====================

if runBetaRISSensitivity

    fprintf('\nRunning RIS path attenuation sensitivity test...\n');

    Table_BetaRIS = runBetaRISSensitivityExperiment( ...
        betaRISListSensitivity, ...
        selectedN, ...
        targetSNRdB, ...
        numSymbols, ...
        numMC, ...
        Pt, ...
        betaD, ...
        betaTR, ...
        betaRU, ...
        rhoDirectList(blockedIndex), ...
        channelMode, ...
        ricianK_dB, ...
        directUsabilityThreshold, ...
        gammaThreshold, ...
        epsVal);

    disp('Table: RIS Path Attenuation Sensitivity, Blocked Link, Ideal Phase');
    disp(Table_BetaRIS);

    writetable(Table_BetaRIS, ...
        fullfile(resultFolder, 'Table_BetaRIS_Sensitivity_Blocked_Ideal.csv'));

%% Modified betaRIS sensitivity plots

figure;
plot(Table_BetaRIS.betaRIS_Value, Table_BetaRIS.SNRGain_dB, ...
    '-o', 'LineWidth', 1.8, 'MarkerSize', 7);
grid on;
xlabel('RIS Path Attenuation Factor, \beta_{RIS}', 'Interpreter', 'tex');
ylabel('SNR Gain over Blocked Direct Link (dB)');
title(sprintf('Sensitivity to RIS Path Attenuation, N = %d, SNR = %d dB', ...
    selectedN, targetSNRdB));
saveas(gcf, fullfile(resultFolder, 'Fig13_BetaRIS_Sensitivity_SNRGain_Modified.png'));

figure;
plot(Table_BetaRIS.betaRIS_Value, Table_BetaRIS.SpectralEfficiency, ...
    '-o', 'LineWidth', 1.8, 'MarkerSize', 7);
grid on;
xlabel('RIS Path Attenuation Factor, \beta_{RIS}', 'Interpreter', 'tex');
ylabel('Spectral Efficiency (bits/s/Hz)');
title(sprintf('Spectral Efficiency Sensitivity to RIS Path Attenuation, N = %d', ...
    selectedN));
saveas(gcf, fullfile(resultFolder, 'Fig14_BetaRIS_Sensitivity_SE_Modified.png'));
end

%% Save complete workspace
save(fullfile(resultFolder, 'RIS_6G_Blockage_PhaseQuantization_Modified_Results.mat'));

fprintf('\nAll figures, tables, and MAT results saved in folder: %s\n', resultFolder);
fprintf('Important reporting note: if BER_raw = 0, report BER < %.3e, not BER = 0.\n', BER_Floor);

end

%% =================================================================
%                       Local Functions
% =================================================================

function symbols = qpskModulator(bits)
% Gray-coded QPSK modulator.
% Mapping:
% 00 ->  1 + j
% 01 -> -1 + j
% 11 -> -1 - j
% 10 ->  1 - j

    if mod(length(bits), 2) ~= 0
        error('Number of bits must be even for QPSK.');
    end

    bitPairs = reshape(bits, 2, []).';

    b1 = bitPairs(:,1);
    b2 = bitPairs(:,2);

    realPart = 1 - 2*b2;
    imagPart = 1 - 2*b1;

    symbols = (realPart + 1j*imagPart) / sqrt(2);
end

function bits = qpskDemodulator(symbols)
% Gray-coded QPSK demodulator consistent with qpskModulator().

    numSymbols = length(symbols);
    bits = zeros(2*numSymbols, 1);

    b1 = imag(symbols) < 0;
    b2 = real(symbols) < 0;

    bits(1:2:end) = b1;
    bits(2:2:end) = b2;
end

function h = generateFlatFadingChannel(N, channelMode, ricianK_dB)
% Generate flat fading channel coefficients.
% Rayleigh: h ~ CN(0,1)
% Rician : LoS component plus scattered component

    switch lower(channelMode)

        case 'rayleigh'
            h = (randn(N,1) + 1j*randn(N,1)) / sqrt(2);

        case 'rician'
            K = 10^(ricianK_dB/10);
            hLOS = ones(N,1);
            hNLOS = (randn(N,1) + 1j*randn(N,1)) / sqrt(2);
            h = sqrt(K/(K+1))*hLOS + sqrt(1/(K+1))*hNLOS;

        otherwise
            error('Unsupported channel mode. Use Rayleigh or Rician.');
    end
end

function phiRIS = designRISPhase(hD_blocked, cascadedChannel, phaseBits, threshold)
% RIS phase design with ideal or finite-bit phase quantization.

    if abs(hD_blocked) >= threshold
        referencePhase = angle(hD_blocked);
    else
        referencePhase = 0;
    end

    thetaIdeal = referencePhase - angle(cascadedChannel);
    thetaIdeal = mod(thetaIdeal, 2*pi);

    thetaQuantized = quantizePhase(thetaIdeal, phaseBits);

    phiRIS = exp(1j * thetaQuantized);
end

function thetaQ = quantizePhase(theta, phaseBits)
% Quantize phase to B-bit RIS phase states.
% phaseBits = Inf means ideal continuous phase.

    theta = mod(theta, 2*pi);

    if isinf(phaseBits)
        thetaQ = theta;
    else
        L = 2^phaseBits;
        delta = 2*pi / L;
        thetaQ = delta * round(theta / delta);
        thetaQ = mod(thetaQ, 2*pi);
    end
end

function evmPercent = computeEVM(txSymbols, rxEqualizedSymbols)
% Compute RMS error vector magnitude in percent.

    errorVector = rxEqualizedSymbols - txSymbols;

    evmRMS = sqrt( ...
        mean(abs(errorVector).^2) / ...
        mean(abs(txSymbols).^2) );

    evmPercent = 100 * evmRMS;
end

function labels = createRISSizeLabels(NrisList)

    labels = cell(1, length(NrisList));

    for ii = 1:length(NrisList)
        labels{ii} = sprintf('RIS N=%d', NrisList(ii));
    end
end

function Table_BetaRIS = runBetaRISSensitivityExperiment( ...
    betaRISList, ...
    Nris, ...
    targetSNRdB, ...
    numSymbols, ...
    numMC, ...
    Pt, ...
    betaD, ...
    betaTR, ...
    betaRU, ...
    rhoDirect, ...
    channelMode, ...
    ricianK_dB, ...
    directUsabilityThreshold, ...
    gammaThreshold, ...
    epsVal)

    bitsPerSymbol = 2;
    numBits = numSymbols * bitsPerSymbol;
    noiseVariance = Pt / (10^(targetSNRdB/10));
    BER_Floor_Local = 1/(numMC*numBits);

    numBeta = length(betaRISList);

    BER_raw = zeros(numBeta, 1);
    BER_display = zeros(numBeta, 1);
    SNRGain_dB = zeros(numBeta, 1);
    SpectralEfficiency = zeros(numBeta, 1);
    EVM_percent = zeros(numBeta, 1);
    ReceivedPower_dB = zeros(numBeta, 1);
    OutageProbability = zeros(numBeta, 1);

    for ib = 1:numBeta

        betaRIS_current = betaRISList(ib);

        errorTotal = 0;
        totalBits = 0;

        gammaRIS_MC = zeros(numMC, 1);
        gammaDirectMC = zeros(numMC, 1);
        seMC = zeros(numMC, 1);
        evmMC = zeros(numMC, 1);
        prMC = zeros(numMC, 1);
        outageMC = zeros(numMC, 1);

        for imc = 1:numMC

            txBits = randi([0 1], numBits, 1);
            txSymbols = qpskModulator(txBits);

            hD = sqrt(betaD) * generateFlatFadingChannel(1, channelMode, ricianK_dB);
            hD_blocked = sqrt(rhoDirect) * hD;

            hTR = sqrt(betaTR) * generateFlatFadingChannel(Nris, channelMode, ricianK_dB);
            hRU = sqrt(betaRU) * generateFlatFadingChannel(Nris, channelMode, ricianK_dB);

            cascadedChannel = hRU .* hTR;

            phiRIS = designRISPhase( ...
                hD_blocked, ...
                cascadedChannel, ...
                Inf, ...
                directUsabilityThreshold);

            hRIS = sqrt(betaRIS_current) * sum(cascadedChannel .* phiRIS) / sqrt(Nris);
            hEq = hD_blocked + hRIS;

            noise = sqrt(noiseVariance/2) * ...
                (randn(numSymbols,1) + 1j*randn(numSymbols,1));

            hEq_safe = hEq;
            if abs(hEq_safe) < epsVal
                hEq_safe = epsVal;
            end

            yRIS = hEq .* txSymbols + noise;
            xHatRIS = yRIS ./ hEq_safe;
            rxBitsRIS = qpskDemodulator(xHatRIS);

            errorTotal = errorTotal + sum(txBits ~= rxBitsRIS);
            totalBits = totalBits + numBits;

            gammaDirect = Pt * abs(hD_blocked)^2 / noiseVariance;
            gammaRIS = Pt * abs(hEq)^2 / noiseVariance;
            prRIS = Pt * abs(hEq)^2;

            gammaDirectMC(imc) = gammaDirect;
            gammaRIS_MC(imc) = gammaRIS;
            seMC(imc) = log2(1 + gammaRIS);
            evmMC(imc) = computeEVM(txSymbols, xHatRIS);
            prMC(imc) = prRIS;
            outageMC(imc) = double(gammaRIS < gammaThreshold);
        end

        BER_raw(ib) = errorTotal / totalBits;
        BER_display(ib) = max(BER_raw(ib), BER_Floor_Local);

        meanGammaRIS = mean(gammaRIS_MC);
        meanGammaDirect = mean(gammaDirectMC);

        SNRGain_dB(ib) = 10*log10((meanGammaRIS + epsVal)/(meanGammaDirect + epsVal));
        SpectralEfficiency(ib) = mean(seMC);
        EVM_percent(ib) = mean(evmMC);
        ReceivedPower_dB(ib) = 10*log10(mean(prMC) + epsVal);
        OutageProbability(ib) = mean(outageMC);
    end

    betaRIS_Value = betaRISList(:);

    Table_BetaRIS = table( ...
        betaRIS_Value, ...
        BER_raw, ...
        BER_display, ...
        SNRGain_dB, ...
        SpectralEfficiency, ...
        EVM_percent, ...
        ReceivedPower_dB, ...
        OutageProbability);
end