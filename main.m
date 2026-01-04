%% Complete Binaural Room Renderer - Phase 4: Visualization & Fix
% Upgraded for Master's Portfolio
clear; close all; clc;

%% ==========================================
%% Step 0: Parameters & Settings
%% ==========================================
fs = 48000;                     
roomDims = [4, 5, 2.8];    
sourcePos = [2.0, 3.5, 1.7]; % Initial Source Pos

% [FIX] Receiver Position Offset
% 원인 해결: 청취자를 정중앙에서 살짝 이동시켜, 음원과의 거리가 변하도록 만듦.
% 그래야 도플러 효과와 거리 감쇠가 들립니다.
receiverPos = [2.0, 2.0, 1.7];  

maxOrder = 2;                   
c = 343;                        

% Material Database
matDB = struct();
matDB.Concrete      = [0.01, 0.01, 0.02, 0.02, 0.02, 0.02];
matDB.GlassWindow   = [0.35, 0.25, 0.18, 0.12, 0.07, 0.04];
matDB.WoodPanel     = [0.28, 0.22, 0.17, 0.09, 0.10, 0.11];
matDB.HeavyCarpet   = [0.02, 0.06, 0.14, 0.37, 0.60, 0.65];
matDB.PlasterBoard  = [0.29, 0.10, 0.05, 0.04, 0.07, 0.09];
assignedMaterials = {'Concrete', 'PlasterBoard', 'GlassWindow', 'WoodPanel', 'PlasterBoard', 'HeavyCarpet'};
centerFreqs = [125, 250, 500, 1000, 2000, 4000];

% FFT & Signal Settings
FFTLength = 512;
OneSidedLength = FFTLength/2 + 1;
fVec = linspace(0, fs/2, OneSidedLength);

%% ==========================================
%% Step 1: Prepare Wall Filters
%% ==========================================
fprintf('Computing Wall Filters...\n');
faceResponses = cell(6,1);
for i = 1:6
    matName = assignedMaterials{i};
    alphaCoeffs = matDB.(matName);
    interpFreqs = [0, centerFreqs, fs/2];
    interpAlpha = [alphaCoeffs(1), alphaCoeffs, alphaCoeffs(end)];
    alphaCurve = interp1(interpFreqs, interpAlpha, fVec, 'pchip');
    alphaCurve = max(0, min(1, alphaCurve));
    faceResponses{i} = sqrt(1 - alphaCurve).'; 
end

%% ==========================================
%% Step 2: Load HRTF
%% ==========================================
% (Assuming SOFA file exists in path)
sofaFilename = 'H10_48K_24bit_256tap_FIR_SOFA.sofa'; 
if exist(sofaFilename, 'file')
    s = sofaread(sofaFilename);
else
    % Download if missing (optional helper)
    disp('Downloading SOFA file...');
    downloadFolder = matlab.internal.examples.downloadSupportFile("audio","SOFA/SOFA.zip");
    unzip(downloadFolder, tempdir);
    addpath(fullfile(tempdir,"SOFA"));
    s = sofaread(sofaFilename);
end

%% ==========================================
%% Step 3: Define Moving Source Trajectory
%% ==========================================
T_motion = 5; 
numFrames = T_motion * fs;
t_vec = (0:numFrames-1)' / fs;

% Circular trajectory
radius = 1.5; 
omega = 2 * pi * 0.2; 
srcTraj = zeros(numFrames, 3);
% Center of circle is [2.0, 2.5] (Room Center)
centerOfRoom = [roomDims(1)/2, roomDims(2)/2];
srcTraj(:,1) = centerOfRoom(1) + radius * cos(omega * t_vec); 
srcTraj(:,2) = centerOfRoom(2) + radius * sin(omega * t_vec); 
srcTraj(:,3) = sourcePos(3); 

fprintf('Simulating Moving Source...\n');

%% ==================================================
%% Step 4: Real-Time Block Processing (Moving Source)
%% ==================================================
[audioIn, fs_in] = audioread('FunkyDrums-44p1-stereo-25secs.mp3');
if size(audioIn,2) > 1, audioIn = mean(audioIn,2); end
if fs_in ~= fs, audioIn = resample(audioIn, fs, fs_in); end
audioIn = [audioIn; zeros(fs*2, 1)]; 
audioIn = audioIn(1:numFrames); 
% sound(audioIn(1:min(end, 10*fs), :), fs);

y_binaural = zeros(numFrames, 2);
fracFilterLen = 63; 
halfLen = floor(fracFilterLen/2);
blockSize = 256;
numBlocks = floor(numFrames / blockSize);

% Output buffer with large margin
olaBuffer = zeros(numFrames + 3*fs, 2);

wb = waitbar(0, 'Processing Moving Source...');
for b = 1:numBlocks
    idxStart = (b-1)*blockSize + 1;
    idxEnd = idxStart + blockSize - 1;
    currSrcPos = srcTraj(idxStart, :);
    
    vec = currSrcPos - receiverPos;
    dist = norm(vec);
    
    exactDelaySamples = (dist / c) * fs;
    intDelay = floor(exactDelaySamples);
    fracDelay = exactDelaySamples - intDelay;
    
    [az, el, ~] = cartesian2spherical(vec(1), vec(2), vec(3));
    hrir = getHRIR(s, [az, el]);
    
    gain = 1 / dist;
    
    % Fractional Delay (Sinc)
    n_sinc = -halfLen:halfLen;
    sincKernel = sinc(n_sinc - fracDelay) .* hann(fracFilterLen)';
    h_frac = sincKernel / sum(sincKernel);
    
    % [FIX] 필터 합성 (Composite Filter)
    % 두 필터를 먼저 합쳐서 하나의 필터로 만듭니다.
    % 이렇게 해야 Delay 필터의 Tail과 HRTF의 Tail이 모두 보존됩니다.
    h_total_L = conv(h_frac, hrir(:,1));
    h_total_R = conv(h_frac, hrir(:,2));
    
    % 입력 블록 가져오기
    inBlock = audioIn(idxStart:idxEnd);
    
    % [FIX] Full Convolution 수행
    % 'same'을 쓰지 않고, 늘어난 길이(Tail)를 모두 가져옵니다.
    outL = conv(inBlock, h_total_L);
    outR = conv(inBlock, h_total_R);
    
    % Overlap-Add-ish (Simple accumulation)
    writePos = idxStart + intDelay - halfLen;
    writePos = max(writePos, 1);
    lenOut = length(outL);
    olaBuffer(writePos:writePos+lenOut-1, 1) = ...
        olaBuffer(writePos:writePos+lenOut-1, 1) + gain * outL;

    olaBuffer(writePos:writePos+lenOut-1, 2) = ...
        olaBuffer(writePos:writePos+lenOut-1, 2) + gain * outR;
end
% Trim extra margin
y_binaural = olaBuffer(1:numFrames, :);
close(wb);

%% ==========================================
%% Step 5: Static Room Reflections
%% ==========================================
fprintf('Computing Static Room Reflections...\n');
room.Dim = roomDims;
room.src = mean(srcTraj, 1); 
room.rec = receiverPos;
paths = computeImageSourcePaths(room, maxOrder);

binauralPaths = cell(size(paths));
for i = 1:length(paths)
    if paths(i).order == 0, continue; end 
    
    hits = paths(i).faceHits;
    WallFilterMag = ones(OneSidedLength, 1);
    for f=1:6, if hits(f)>0, WallFilterMag = WallFilterMag .* (faceResponses{f}.^hits(f)); end, end
    twoSided = [WallFilterMag; conj(WallFilterMag(end-1:-1:2))];
    h_wall = real(ifft(twoSided, FFTLength));
    h_wall = fftshift(h_wall); h_wall = h_wall(1:256); 
    
    dirVec = paths(i).direction;
    [az, el, ~] = cartesian2spherical(dirVec(1), dirVec(2), dirVec(3));
    hrir = getHRIR(s, [az, el]);
    
    h_filt = [filter(h_wall, 1, hrir(:,1)), filter(h_wall, 1, hrir(:,2))];
    
    exactDelay = (paths(i).distance / c) * fs;
    intD = floor(exactDelay);
    fracD = exactDelay - intD;
    
    n_sinc = -15:15; 
    h_frac = sinc(n_sinc - fracD) .* hann(31)';
    h_finalL = conv(h_filt(:,1), h_frac);
    h_finalR = conv(h_filt(:,2), h_frac);
    
    gain = 1/paths(i).distance;
    padLen = intD + length(h_finalL);
    irPath = zeros(padLen, 2);
    irPath(intD+1:end, 1) = h_finalL * gain;
    irPath(intD+1:end, 2) = h_finalR * gain;
    binauralPaths{i} = irPath;
end

maxLenRefl = max(cellfun(@(x) size(x,1), binauralPaths));
reflIR = zeros(maxLenRefl, 2);
for i=1:length(binauralPaths)
    if isempty(binauralPaths{i}), continue; end
    L = size(binauralPaths{i},1);
    reflIR(1:L, :) = reflIR(1:L, :) + binauralPaths{i};
end

%% ==========================================
%% Step 6: Combine & Save
%% ==========================================
reflectionGain = 4.0;
y_refl_L = conv(audioIn, reflIR(:,1));
y_refl_R = conv(audioIn, reflIR(:,2));
y_refl = [y_refl_L, y_refl_R] * reflectionGain;

L_final = max(length(y_binaural), length(y_refl));
y_total = zeros(L_final, 2);
y_total(1:length(y_binaural), :) = y_binaural;
y_total(1:length(y_refl), :) = y_total(1:length(y_refl), :) + y_refl;

y_total = y_total / max(abs(y_total(:))) * 0.95;
audiowrite('Phase4_Visualized_Fixed.wav', y_total, fs);
sound(y_total(1:min(end, 10*fs), :), fs);

%% ==========================================
%% Step 7: VISUALIZATION (Requested)
%% ==========================================

% 7-1. IR Visualization (Left vs Right)
t_ir = (0:length(reflIR)-1)/fs * 1000; % ms
figure('Name', 'Impulse Response Analysis', 'Color', 'w', 'Position', [100 100 1000 600]);

subplot(2,2,1);
plot(t_ir, reflIR(:,1), 'b'); title('Left Ear IR (Time)'); 
xlabel('Time (ms)'); ylabel('Amp'); grid on; axis tight;

subplot(2,2,2);
plot(t_ir, reflIR(:,2), 'r'); title('Right Ear IR (Time)');
xlabel('Time (ms)'); ylabel('Amp'); grid on; axis tight;

subplot(2,2,[3 4]);
hold on;
plot(t_ir, 20*log10(abs(reflIR(:,1))+eps), 'b', 'LineWidth', 1.2);
plot(t_ir, 20*log10(abs(reflIR(:,2))+eps), 'r', 'LineWidth', 1.2);
title('Log-Magnitude Decay: Left(Blue) vs Right(Red)');
xlabel('Time (ms)'); ylabel('Magnitude (dB)');
legend('Left Ear', 'Right Ear'); grid on; ylim([-80 0]);
hold off;

% 7-2. Room Animation & Path Visualization
fprintf('Starting 3D Room Animation...\n');
figure('Name', 'Real-time Source Movement', 'Color', 'w', 'Position', [100 100 800 600]);
axis equal; grid on; hold on;
xlim([0 roomDims(1)]); ylim([0 roomDims(2)]); zlim([0 roomDims(3)]);
view(3); xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
title('Acoustic Ray Tracing & Moving Source');

% Draw Room Box
boxX = [0 roomDims(1) roomDims(1) 0 0];
boxY = [0 0 roomDims(2) roomDims(2) 0];
plot3(boxX, boxY, zeros(1,5), 'k-', 'LineWidth', 2); % Floor
plot3(boxX, boxY, ones(1,5)*roomDims(3), 'k-', 'LineWidth', 2); % Ceiling
for k=1:4
    plot3([boxX(k) boxX(k)], [boxY(k) boxY(k)], [0 roomDims(3)], 'k-');
end

% Plot Receiver
plot3(receiverPos(1), receiverPos(2), receiverPos(3), 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
text(receiverPos(1), receiverPos(2), receiverPos(3)+0.2, 'Receiver');

% Plot Static Paths (Background - ISM)
% Only plotting 1st order reflections for clarity
for i = 1:length(paths)
    if paths(i).order == 1
        % Approximate visual representation (Image Source Method)
        % For exact reflection point: need line-plane intersection. 
        % Here we just draw line from Image Source to Receiver for visualization concept
        % (Real ray is folded, but image source line is mathematically equivalent)
        
        % Reflect Source (Mean Pos)
        hitFace = find(paths(i).faceHits);
        imgSrc = reflectPoint(room.src, hitFace, roomDims);
        
        % Draw line from Image Source to Receiver (Dashed)
        line([imgSrc(1) receiverPos(1)], [imgSrc(2) receiverPos(2)], [imgSrc(3) receiverPos(3)], ...
            'Color', [0.7 0.7 0.7], 'LineStyle', ':');
            
        % Draw direct line segment for the ray inside room (Approximate)
        % Note: Accurate drawing requires intersection calculation.
        % For this demo, we show the Image Source geometry.
        plot3(imgSrc(1), imgSrc(2), imgSrc(3), 'mx'); 
    end
end

% Animation Loop
hSrc = plot3(srcTraj(1,1), srcTraj(1,2), srcTraj(1,3), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
hTrail = plot3(srcTraj(1,1), srcTraj(1,2), srcTraj(1,3), 'r-');
hDirectRay = plot3([srcTraj(1,1) receiverPos(1)], [srcTraj(1,2) receiverPos(2)], [srcTraj(1,3) receiverPos(3)], 'g-', 'LineWidth', 2);

% Animation step size
step = 500; 

for n = 1:step:numFrames
    currPos = srcTraj(n,:);
    
    % Update Source
    set(hSrc, 'XData', currPos(1), 'YData', currPos(2), 'ZData', currPos(3));
    
    % Update Trail
    set(hTrail, 'XData', srcTraj(1:n,1), 'YData', srcTraj(1:n,2), 'ZData', srcTraj(1:n,3));
    
    % Update Direct Ray (Green)
    set(hDirectRay, 'XData', [currPos(1) receiverPos(1)], ...
                   'YData', [currPos(2) receiverPos(2)], ...
                   'ZData', [currPos(3) receiverPos(3)]);
               
    title(sprintf('Time: %.2f s | Pos: [%.2f, %.2f]', n/fs, currPos(1), currPos(2)));
    drawnow limitrate;
end

%% ==========================================
%% Step 8: Comparison (Direct vs Total)
%% ==========================================

% 1. Direct Sound만 따로 저장 (비교 청취용)
% y_binaural은 이미 Step 4에서 계산된 '순수 직접음'입니다.
y_direct_norm = y_binaural / max(abs(y_binaural(:))) * 0.95;
audiowrite('Comparison_DirectOnly.wav', y_direct_norm, fs);
fprintf('Saved: Comparison_DirectOnly.wav\n');

% 2. 시각적 비교 (Time Domain)
% Direct Sound에는 없는 '잔향(Tail)'이 Total에는 붙어있는 것을 보여줍니다.
figure('Name', 'Direct vs Total Comparison', 'Color', 'w', 'Position', [100 100 1000 600]);

% 시간 축 맞추기 (y_total이 반사음 때문에 더 길 수 있음)
lenComp = min(length(y_binaural), length(y_total));
t_comp = (0:lenComp-1)/fs;

subplot(2,1,1);
plot(t_comp, y_binaural(1:lenComp, 1), 'b'); hold on;
plot(t_comp, y_total(1:lenComp, 1), 'r', 'Color', [1 0 0 0.5]); % 빨간색 투명도 50%
title('Waveform Comparison (Left Ear)');
legend('Direct Only (Dry)', 'Total (Wet with Reverb)');
xlabel('Time (s)'); ylabel('Amplitude');
grid on; axis tight;
% 줌인해서 보여주기 (초반부 과도응답 구간)
xlim([2.0 2.05]); 
title('Waveform Zoom-in (Direct vs Total)');

% 3. 스펙트로그램 비교 (Frequency Domain)
% 반사음이 어떻게 소리의 빈 공간을 채우는지 보여줍니다.
subplot(2,2,3);
spectrogram(y_binaural(:,1), 512, 256, 512, fs, 'yaxis');
title('Spectrogram: Direct Only');
clim([-100 -20]); % 컬러 스케일 고정

subplot(2,2,4);
spectrogram(y_total(:,1), 512, 256, 512, fs, 'yaxis');
title('Spectrogram: Total (Direct + Reflections)');
clim([-100 -20]); % 동일 스케일로 비교

sgtitle('Impact of Room Acoustics');


%% Helper Functions
function [az, el, r] = cartesian2spherical(x, y, z)
    r = sqrt(x.^2 + y.^2 + z.^2);
    az = atan2(y, x) * 180/pi;
    el = asin(z ./ (r + eps)) * 180/pi;
end
function hrir = getHRIR(s, desiredPos)
    try
        hrir_raw = interpolateHRTF(s, desiredPos, 'Method', 'spherical');
    catch
        hrir_raw = interpolateHRTF(s.Numerator, s.SourcePosition(:,1:2), desiredPos, 'Algorithm', 'VBAP');
    end
    hrir = squeeze(hrir_raw);
    if size(hrir,1) == 2, hrir = hrir.'; end 
end
function paths = computeImageSourcePaths(room, maxOrder)
    L = room.Dim; src = room.src; rec = room.rec;
    paths = []; idx = 1;
    paths(idx).order = 0; idx=idx+1; 
    
    if maxOrder < 1, return; end
    for f1=1:6
        img1 = reflectPoint(src, f1, L);
        dir1 = rec - img1; d1=norm(dir1);
        fh=zeros(1,6); fh(f1)=1;
        paths(idx).distance=d1; paths(idx).direction=dir1/d1;
        paths(idx).faceHits=fh; paths(idx).order=1; idx=idx+1;
        if maxOrder < 2, continue; end
        for f2=1:6
             img2 = reflectPoint(img1, f2, L);
             dir2 = rec - img2; d2=norm(dir2);
             fh=zeros(1,6); fh(f1)=fh(f1)+1; fh(f2)=fh(f2)+1;
             paths(idx).distance=d2; paths(idx).direction=dir2/d2;
             paths(idx).faceHits=fh; paths(idx).order=2; idx=idx+1;
        end
    end
end
function p = reflectPoint(p0, f, L)
    p=p0;
    switch f
        case 1, p(1)=2*L(1)-p0(1); case 2, p(1)=-p0(1);
        case 3, p(2)=2*L(2)-p0(2); case 4, p(2)=-p0(2);
        case 5, p(3)=2*L(3)-p0(3); case 6, p(3)=-p0(3);
    end
end
