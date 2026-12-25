 % ELE474 Sayısal Sinyal İşleme - Final Proje Uygulaması (14 Haziran Güncellemesi)
% Konu: Dar Bantlı Gürültülerin Pole-Zero Filtreleme ile Temizlenmesi
% Performans Ölçümü: MSE ve SNR (Görsel Karşılaştırmalı)

clear; clc; close all;

%% 1. DOSYA OKUMA VE ÖN ANALİZ (YALNIZCA BOZUK SİNYAL)
fprintf('--- ADIM 1: Gürültülü Sinyal Yükleme ---\n');
filename_bozuk = 'hileli_bozuk.wav';
filename_orjinal = 'hilel_orjinal.mp3';

if ~exist(filename_bozuk, 'file')
    error('Hata: Gürültülü ses dosyası bulunamadı!');
end

[y_bozuk, fs] = audioread(filename_bozuk);
y_bozuk_mono = y_bozuk(:, 1);
L = length(y_bozuk_mono);
t = (0:L-1)/fs;

%% 2. OTONOM GÜRÜLTÜ TESPİTİ (0 Hz'den İtibaren)
fprintf('\n--- ADIM 2: Otonom Gürültü Tespiti (Orijinal Dosyaya Bakılmadan) ---\n');
Y = fft(y_bozuk_mono);
f = (0:L-1)*(fs/L);
Y_mag = abs(Y)/L;
f_half = f(1:floor(L/2))';
Y_mag_half = Y_mag(1:floor(L/2));

% Dinamik Eşik ile Zemin Tespiti
window_size = round(500 * L / fs); 
Y_floor = movmedian(Y_mag_half, window_size); 
Y_std = movstd(Y_mag_half, window_size);
threshold = Y_floor + 8 * Y_std;

% 0 Hz'den itibaren tüm pikleri tespit et
[~, locs, w, p] = findpeaks(Y_mag_half, 'MinPeakDistance', 1000/(fs/L));

% Sadece eşiği aşan ve dar bantlı (saf sinüs tonu karakteristikli: width <= 2.0 bins) pikleri filtrele
% Bu sayede bas bölgesindeki geniş müzik piki (45.60 Hz) otonom olarak elenir.
valid_indices = [];
for i = 1:length(locs)
    idx = locs(i);
    if Y_mag_half(idx) > threshold(idx) && w(i) <= 2.0
        valid_indices = [valid_indices, i];
    end
end

% Kalan geçerli pikleri çıkıntılıklarına (prominence) göre sırala ve en büyük 5 tanesini seç
valid_prominences = p(valid_indices);
[~, sort_idx] = sort(valid_prominences, 'descend');
top_indices = valid_indices(sort_idx(1:min(5, length(sort_idx))));

noise_freqs = f_half(locs(top_indices));
noise_freqs = sort(noise_freqs);

fprintf('Otonom Olarak Tespit Edilen Gürültü Frekansları:\n');
for i = 1:length(noise_freqs)
    fprintf('F%d: %.2f Hz\n', i, noise_freqs(i));
end

%% 3. POLE-ZERO NOTCH FİLTRE TASARIMI
fprintf('\n--- ADIM 3: Pole-Zero Filtre Tasarımı ---\n');
r = 0.99; 
B_total = 1; A_total = 1;

for i = 1:length(noise_freqs)
    w0 = 2 * pi * noise_freqs(i) / fs;
    b = [1, -2*cos(w0), 1];
    a = [1, -2*r*cos(w0), r^2];
    B_total = conv(B_total, b);
    A_total = conv(A_total, a);
end

%% 4. FİLTRE UYGULAMASI VE ÇIKTI DOSYASI YAZIMI
fprintf('\n--- ADIM 4: Filtreleme ve Çıktı Dosyası Yazımı ---\n');

% Sıfır-Fazlı Filtreleme (Gecikmeyi ve faz kaymasını yok eder)
y_filtered_stereo = filtfilt(B_total, A_total, y_bozuk); 
y_filtered_mono = y_filtered_stereo(:, 1);

% Filtreli sinyali %95 genliğe normalize et ve kaydet
y_filtered_stereo_save = y_filtered_stereo / max(abs(y_filtered_stereo(:))) * 0.95;
audiowrite('temizlenmiş_ses_matlab.wav', y_filtered_stereo_save, fs);

%% 5. REFERANS DOSYA İLE PERFORMANS ANALİZİ (MSE VE SNR HESABI)
fprintf('\n--- ADIM 5: Orijinal Sinyal ile Performans Karşılaştırması ---\n');

if ~exist(filename_orjinal, 'file')
    warning('Orijinal temiz ses dosyası bulunamadığı için SNR/MSE hesaplanamadı.');
else
    [y_orj, fs_orj] = audioread(filename_orjinal);
    if fs ~= fs_orj
        y_orj = resample(y_orj, fs, fs_orj);
    end
    y_orj_mono = y_orj(:, 1);
    
    % Uzunlukları eşitle (Kırpma)
    L_eval = min([length(y_bozuk_mono), length(y_orj_mono), length(y_filtered_mono)]);
    y_bozuk_mono_eval = y_bozuk_mono(1:L_eval);
    y_orj_mono_eval = y_orj_mono(1:L_eval);
    y_filtered_mono_eval = y_filtered_mono(1:L_eval);
    
    % Sinyalleri Hizala (MP3 kodlama gecikmesini düzelt)
    try
        delay = finddelay(y_orj_mono_eval, y_bozuk_mono_eval);
    catch
        [c, lags] = xcorr(y_bozuk_mono_eval(1:min(L_eval, 100000)), y_orj_mono_eval(1:min(L_eval, 100000)));
        [~, max_idx] = max(abs(c));
        delay = lags(max_idx);
    end
    
    fprintf('Hizalama İçin Belirlenen Gecikme: %d örnek\n', delay);
    
    % Gecikmeye göre hizalama dilimlemesi
    if delay > 0
        y_orj_mono_aligned = y_orj_mono_eval(1:end-delay);
        y_bozuk_mono_aligned = y_bozuk_mono_eval(delay+1:end);
        y_filtered_mono_aligned = y_filtered_mono_eval(delay+1:end);
    elseif delay < 0
        delay_abs = abs(delay);
        y_orj_mono_aligned = y_orj_mono_eval(delay_abs+1:end);
        y_bozuk_mono_aligned = y_bozuk_mono_eval(1:end-delay_abs);
        y_filtered_mono_aligned = y_filtered_mono_eval(1:end-delay_abs);
    else
        y_orj_mono_aligned = y_orj_mono_eval;
        y_bozuk_mono_aligned = y_bozuk_mono_eval;
        y_filtered_mono_aligned = y_filtered_mono_eval;
    end
    
    % Normalizasyon (Karşılaştırma için sinyalleri %95 genliğe eşitle)
    y_orj_mono_aligned = y_orj_mono_aligned / max(abs(y_orj_mono_aligned)) * 0.95;
    y_bozuk_mono_aligned = y_bozuk_mono_aligned / max(abs(y_bozuk_mono_aligned)) * 0.95;
    y_filtered_mono_aligned = y_filtered_mono_aligned / max(abs(y_filtered_mono_aligned)) * 0.95;
    
    % MSE ve SNR Hesaplama
    mse_val = mean((y_orj_mono_aligned - y_filtered_mono_aligned).^2);
    signal_power = mean(y_orj_mono_aligned.^2);
    noise_power_before = mean((y_orj_mono_aligned - y_bozuk_mono_aligned).^2);
    noise_power_after = mean((y_orj_mono_aligned - y_filtered_mono_aligned).^2);
    
    snr_before = 10 * log10(signal_power / noise_power_before);
    snr_after = 10 * log10(signal_power / noise_power_after);
    
    fprintf('MSE Değeri: %.8f\n', mse_val);
    fprintf('SNR (Filtre Öncesi): %.2f dB\n', snr_before);
    fprintf('SNR (Filtre Sonrası): %.2f dB\n', snr_after);
    
    % Klasör Kontrolü (rapor klasörü yoksa otomatik oluştur)
    if ~exist('rapor', 'dir')
        mkdir('rapor');
    end
    
    % FİGÜR 1: Pole-Zero ve Frekans Cevabı
    fig1 = figure('Name', 'Figür 1: Filtre Karakteristigi', 'Position', [50 50 1000 400], 'Color', 'w');
    subplot(1,2,1); zplane(B_total, A_total); title('Z-Düzlemi: Pole-Zero Yerleşimi');
    subplot(1,2,2); [H, w_plot] = freqz(B_total, A_total, 8192, fs);
    plot(w_plot, 20*log10(abs(H))); grid on; title('Magnitude Response (Notch Depth)');
    xlabel('Frekans (Hz)'); ylabel('dB'); axis([0 fs/2 -60 5]);
    saveas(fig1, 'Filtre_Karakteristigi.png');
    saveas(fig1, 'rapor/Filtre_Karakteristigi.png');
    
    % FİGÜR 2: Spektrogram ve Spektrum Karşılaştırması
    fig2 = figure('Name', 'Figür 2: Spektral Temizleme Kaniti', 'Position', [100 100 1100 600], 'Color', 'w');
    subplot(2,2,1); spectrogram(y_bozuk_mono_aligned, 1024, 512, 1024, fs, 'yaxis'); title('Bozuk Sinyal (Spektrogram)');
    subplot(2,2,2); spectrogram(y_filtered_mono_aligned, 1024, 512, 1024, fs, 'yaxis'); title('Filtreli Sinyal (Spektrogram)');
    subplot(2,2,3); plot(f_half, 20*log10(Y_mag_half + 1e-10)); grid on; title('Bozuk Spektrum'); xlim([0 22050]);
    Y_filt_mag = abs(fft(y_filtered_mono_aligned))/length(y_filtered_mono_aligned);
    f_filt = (0:length(y_filtered_mono_aligned)-1)*(fs/length(y_filtered_mono_aligned));
    subplot(2,2,4); plot(f_filt(1:floor(length(y_filtered_mono_aligned)/2)), 20*log10(Y_filt_mag(1:floor(length(y_filtered_mono_aligned)/2)) + 1e-10)); grid on; title('Filtreli Spektrum'); xlim([0 22050]);
    saveas(fig2, 'Spektral_Temizleme.png');
    saveas(fig2, 'rapor/Spektral_Temizleme.png');
    
    % FİGÜR 3: PERFORMANS METRİKLERİ VE HATA SİNYALİ
    fig3 = figure('Name', 'Figür 3: Performans Metrikleri', 'Position', [150 150 1000 600], 'Color', 'w');
    t_aligned = (0:length(y_orj_mono_aligned)-1)/fs;
    sample_range = round(1.0*fs : 1.05*fs);
    subplot(2,1,1);
    plot(t_aligned(sample_range), y_orj_mono_aligned(sample_range), 'k', 'LineWidth', 1.5); hold on;
    plot(t_aligned(sample_range), y_filtered_mono_aligned(sample_range), 'g--', 'LineWidth', 1);
    title('Zaman Domeni Kıyaslama (Orijinal vs Filtrelenmiş)');
    legend('Orijinal', 'Filtrelenmiş'); xlabel('Zaman (s)'); ylabel('Genlik'); grid on;
    
    error_signal = y_orj_mono_aligned - y_filtered_mono_aligned;
    subplot(2,1,2);
    plot(t_aligned(sample_range), error_signal(sample_range), 'r');
    title(['Hata Sinyali (Fark) - MSE: ', num2str(mse_val, '%.8f')]);
    xlabel('Zaman (s)'); ylabel('Hata'); grid on;
    
    annotation('textbox', [0.72, 0.02, 0.25, 0.15], 'String', { ...
        ['MSE: ', num2str(mse_val, '%.8f')], ...
        ['SNR Before: ', num2str(snr_before, '%.2f'), ' dB'], ...
        ['SNR After: ', num2str(snr_after, '%.2f'), ' dB'], ...
        ['Improvement: ', num2str(snr_after-snr_before, '%.2f'), ' dB']}, ...
        'EdgeColor', 'blue', 'LineWidth', 2, 'BackgroundColor', 'white', 'FontSize', 9);
    saveas(fig3, 'Performans_Metrikleri.png');
    saveas(fig3, 'rapor/Performans_Metrikleri.png');
    
    fprintf('\nGrafikler hem ana klasöre hem de rapor/ klasörüne PNG olarak kaydedildi.\n');
end
