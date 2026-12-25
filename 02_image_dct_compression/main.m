function main()
%MAIN  ELE 474 DSP Projesi - ana betik.
%
%   Uc test goruntusunu kodlar, cozer, olcer ve results.csv dosyasini uretir.
%   Calistirmak icin MATLAB'de klasoru acip Command Window'a "main" yazin.
%
%   Akis (her goruntu icin):
%     1) lambda izgarasindaki her deger icin, PSNR >= hedef kalacak sekilde
%        en buyuk s degerini ikili aramayla bul (buyuk s = kucuk dosya)
%     2) en kucuk dosyayi veren (lambda, s) ciftini sec
%     3) o ciftle compressed/*.bin uret
%     4) DOSYADAN cozup reconstructed/*.png yaz ve PSNR'i dogrula
%     5) ayni PSNR'a en yakin JPEG ciktisini bul
%     6) sonuclari results.csv'ye yaz
%
%   PSNR her yerde round(recon) uzerinden, yani TESLIM EDILEN 8-bit goruntu
%   uzerinden olculur. Ondalikli matris uzerinden olcmek PSNR'i ~0.02 dB
%   yuksek gosterir ve 35 dB barajini yaniltici sekilde gecirir.

    % ------------------------------------------------------------ ayarlar
    IMAGES      = {'cameraman.png', 'barbara.png', 'boat.png'};
    NAMES       = {'Cameraman', 'Barbara', 'Boat'};

    TARGET_PSNR = 35.00;      % foyun zorunlu baraji
    SEARCH_PSNR = 35.03;      % arama hedefi (kucuk guvenlik payi)
    LAMBDA_GRID = [3 5 7 9 11 15 20];    % RD takas katsayisi adaylari
    S_LO        = 0.20;       % ikili arama alt siniri
    S_HI        = 1.20;       % ikili arama ust siniri
    N_ITER      = 9;          % ikili arama adim sayisi

    % --------------------------------------------------------- hazirlik
    if ~exist('compressed', 'dir'),    mkdir('compressed');    end
    if ~exist('reconstructed', 'dir'), mkdir('reconstructed'); end

    tmp_bin = fullfile(tempdir, 'pjpg_search_tmp.bin');
    rows    = {};
    t_all   = tic;

    fprintf('\n=====================================================\n');
    fprintf(' ELE 474 - Ongorulu JPEG-benzeri sikistirma\n');
    fprintf('=====================================================\n');

    % ============================================================
    %  GORUNTU DONGUSU
    % ============================================================
    for ii = 1:numel(IMAGES)
        img_path = IMAGES{ii};
        name     = NAMES{ii};

        if ~exist(img_path, 'file')
            alt_path = strrep(img_path, '.png', '_512.png');
            if exist(alt_path, 'file')
                img_path = alt_path;
            else
                error('Dosya bulunamadi: %s veya %s', IMAGES{ii}, alt_path);
            end
        end
        orig_u8 = imread(img_path);
        if size(orig_u8, 3) > 1
            orig_u8 = rgb2gray(orig_u8);
        end
        orig = double(orig_u8);
        [h, w] = size(orig);
        npix = h * w;

        fprintf('\n--- %s (%dx%d) ---\n', name, h, w);
        t_img = tic;

        % --- 1) lambda izgarasi uzerinde arama ---
        best_size = Inf;
        best_s    = NaN;
        best_lam  = NaN;

        for lam = LAMBDA_GRID
            [s_i, sz_i, p_i] = find_best_s(img_path, tmp_bin, lam, orig, ...
                                           SEARCH_PSNR, S_LO, S_HI, N_ITER);
            if isnan(s_i)
                fprintf('   lambda=%-4.1f  ->  hedef PSNR tutturulamadi\n', lam);
                continue;
            end
            fprintf('   lambda=%-4.1f  s=%.4f  PSNR=%.3f  %6d byte\n', ...
                    lam, s_i, p_i, sz_i);
            if sz_i < best_size
                best_size = sz_i;
                best_s    = s_i;
                best_lam  = lam;
            end
        end

        if isnan(best_s)
            error('main:nosolution', '%s icin hedef PSNR saglanamadi.', name);
        end

        % --- 2-3) secilen ciftle nihai dosyayi uret ---
        [~, base] = fileparts(img_path);
        bin_path  = fullfile('compressed',    [base '.bin']);
        png_path  = fullfile('reconstructed', [base '_recon.png']);

        our_size = encoder(img_path, bin_path, best_s, best_lam);

        % --- 4) DOSYADAN coz ve dogrula ---
        rec      = decoder(bin_path, png_path);
        our_psnr = compute_psnr(orig, rec);

        our_bpp = 8 * our_size / npix;
        fprintf('   SECILEN: lambda=%.1f  s=%.4f  ->  %d byte  bpp=%.4f  PSNR=%.3f dB\n', ...
                best_lam, best_s, our_size, our_bpp, our_psnr);

        if our_psnr < TARGET_PSNR
            warning('main:psnr', '%s: PSNR %.3f < %.2f dB baraji!', ...
                    name, our_psnr, TARGET_PSNR);
        end

        % --- 5) ayni PSNR'da JPEG ---
        [jq, jpsnr, jsize] = match_jpeg_psnr(img_path, our_psnr);
        jbpp = 8 * jsize / npix;
        diff_pct = 100 * (jbpp - our_bpp) / jbpp;

        fprintf('   JPEG   : kalite=%d  PSNR=%.3f  %d byte  bpp=%.4f\n', ...
                jq, jpsnr, jsize, jbpp);
        fprintf('   FARK   : %+.2f %%   (PSNR farki %.3f dB)   [%.0f sn]\n', ...
                diff_pct, abs(our_psnr - jpsnr), toc(t_img));

        % --- 6) satirlari biriktir ---
        rows(end+1, :) = { name, ...
                           sprintf('Onerilen yontem (lambda=%.0f)', best_lam), ...
                           sprintf('s=%.4f', best_s), ...
                           our_psnr, our_size, our_bpp, diff_pct };          %#ok<AGROW>
        rows(end+1, :) = { name, 'Standart JPEG', ...
                           sprintf('Q=%d', jq), ...
                           jpsnr, jsize, jbpp, 0 };                          %#ok<AGROW>
    end

    if exist(tmp_bin, 'file')
        delete(tmp_bin);
    end

    % ============================================================
    %  results.csv
    % ============================================================
    ours = 1:2:size(rows,1);
    jpgs = 2:2:size(rows,1);

    avg_our_psnr = mean(cell2mat(rows(ours, 4)));
    avg_our_size = mean(cell2mat(rows(ours, 5)));
    avg_our_bpp  = mean(cell2mat(rows(ours, 6)));
    avg_diff     = mean(cell2mat(rows(ours, 7)));

    avg_jpg_psnr = mean(cell2mat(rows(jpgs, 4)));
    avg_jpg_size = mean(cell2mat(rows(jpgs, 5)));
    avg_jpg_bpp  = mean(cell2mat(rows(jpgs, 6)));

    fid = fopen('results.csv', 'w');
    fprintf(fid, 'Goruntu,Yontem,s / JPEG kalite,PSNR (dB),Dosya boyutu (byte),bpp,JPEG''e gore fark (%%)\n');

    for k = 1:size(rows, 1)
        if mod(k, 2) == 1     % bizim yontem
            fprintf(fid, '%s,%s,%s,%.4f,%d,%.4f,%.2f\n', ...
                    rows{k,1}, rows{k,2}, rows{k,3}, rows{k,4}, rows{k,5}, rows{k,6}, rows{k,7});
        else                  % JPEG referans satiri
            fprintf(fid, '%s,%s,%s,%.4f,%d,%.4f,-\n', ...
                    rows{k,1}, rows{k,2}, rows{k,3}, rows{k,4}, rows{k,5}, rows{k,6});
        end
    end

    fprintf(fid, 'Ortalama,Onerilen yontem,-,%.4f,%.0f,%.4f,%.2f\n', ...
            avg_our_psnr, avg_our_size, avg_our_bpp, avg_diff);
    fprintf(fid, 'Ortalama,Standart JPEG,-,%.4f,%.0f,%.4f,-\n', ...
            avg_jpg_psnr, avg_jpg_size, avg_jpg_bpp);
    fclose(fid);

    % ============================================================
    %  EKRAN OZETI
    % ============================================================
    fprintf('\n=====================================================\n');
    fprintf(' OZET\n');
    fprintf('=====================================================\n');
    fprintf('%-11s %-16s %8s %9s %8s %9s\n', ...
            'Goruntu', 'Yontem', 'PSNR', 'byte', 'bpp', 'fark');
    for k = 1:size(rows, 1)
        if mod(k, 2) == 1
            fprintf('%-11s %-16s %8.3f %9d %8.4f %+8.2f%%\n', ...
                    rows{k,1}, 'Onerilen', rows{k,4}, rows{k,5}, rows{k,6}, rows{k,7});
        else
            fprintf('%-11s %-16s %8.3f %9d %8.4f %9s\n', ...
                    rows{k,1}, 'Standart JPEG', rows{k,4}, rows{k,5}, rows{k,6}, '-');
        end
    end
    fprintf('-----------------------------------------------------\n');
    fprintf('%-11s %-16s %8.3f %9.0f %8.4f %+8.2f%%\n', ...
            'ORTALAMA', 'Onerilen', avg_our_psnr, avg_our_size, avg_our_bpp, avg_diff);
    fprintf('%-11s %-16s %8.3f %9.0f %8.4f %9s\n', ...
            'ORTALAMA', 'Standart JPEG', avg_jpg_psnr, avg_jpg_size, avg_jpg_bpp, '-');
    fprintf('\nToplam sure: %.0f sn\n', toc(t_all));
    fprintf('Uretilenler: compressed/, reconstructed/, results.csv\n\n');
end


% =========================================================================
%  YARDIMCILAR
% =========================================================================

function [best_s, best_size, best_psnr] = find_best_s(img_path, tmp_bin, lam, ...
                                                      orig, target, s_lo, s_hi, n_iter)
%FIND_BEST_S  Hedef PSNR'i saglayan EN BUYUK s degerini ikili aramayla bulur.
%
%   PSNR, s'in azalan fonksiyonudur (buyuk s = kaba nicemleme = dusuk kalite
%   ama kucuk dosya). Bu yuzden hedefi saglayan en buyuk s, en kucuk dosyayi
%   verir.
%
%   Onemli: PSNR round(recon) uzerinden olculur, yani teslim edilecek 8-bit
%   goruntu uzerinden. Ayrica encoder'in ikinci ciktisi kullanilir; boylece
%   arama sirasinda decoder'i tekrar calistirmaya gerek kalmaz (2x hiz).

    lo = s_lo;
    hi = s_hi;
    best_s    = NaN;
    best_size = Inf;
    best_psnr = NaN;

    for it = 1:n_iter
        mid = (lo + hi) / 2;
        [sz, rec] = encoder(img_path, tmp_bin, mid, lam);
        p = compute_psnr(orig, rec);

        if p >= target
            best_s    = mid;
            best_size = sz;
            best_psnr = p;
            lo = mid;              % daha agresif dene
        else
            hi = mid;              % geri cekil
        end
    end

    % hicbir aday tutmadiysa alt siniri bir kez dene
    if isnan(best_s)
        [sz, rec] = encoder(img_path, tmp_bin, s_lo, lam);
        p = compute_psnr(orig, rec);
        if p >= target
            best_s    = s_lo;
            best_size = sz;
            best_psnr = p;
        end
    end
end


function p = compute_psnr(orig, rec)
%COMPUTE_PSNR  Foydeki MSE / PSNR formulleri.
%
%   MSE  = (1/MN) * sum( [I - I_hat]^2 )
%   PSNR = 10 * log10( 255^2 / MSE )
%
%   rec ondalikli gelir; round() ile teslim edilen 8-bit goruntuye cevrilir.
%   Olculen deger ile diske yazilan PNG'nin PSNR'i boylece AYNI olur.

    mse = mean((orig(:) - round(rec(:))).^2);
    if mse == 0
        p = Inf;
    else
        p = 10*log10(255^2 / mse);
    end
end
