function [quality, psnr_val, file_size] = match_jpeg_psnr(image_path, target_psnr, temp_file)
%MATCH_JPEG_PSNR  Hedef PSNR'a en yakin standart JPEG ciktisini bulur.
%
%   [quality, psnr_val, file_size] = match_jpeg_psnr(image_path, target_psnr)
%   [quality, psnr_val, file_size] = match_jpeg_psnr(image_path, target_psnr, temp_file)
%
%   JPEG kalite parametresini 1..100 araliginda tarar, her kalite icin
%   goruntuyu sikistirip acar ve PSNR'i olcer. Hedefe EN YAKIN PSNR'i veren
%   kaliteyi dondurur.
%
%   Standart JPEG yalnizca KARSILASTIRMA amaciyla kullanilir; kendi
%   kodlayicimizin icinde hicbir sekilde yer almaz (foy Bolum 6 ve 11).
%
%   Dosya boyutu icin dir() kullanilir, yani diskteki GERCEK byte sayisi.
%   PSNR, JPEG'in cozulmus uint8 ciktisi uzerinden hesaplanir; bizim
%   yontemimizde de ayni sekilde olculur, boylece karsilastirma adil olur.

    if nargin < 3 || isempty(temp_file)
        temp_file = fullfile(tempdir, 'match_jpeg_tmp.jpg');
    end

    orig_u8 = imread(image_path);
    if size(orig_u8, 3) > 1
        orig_u8 = rgb2gray(orig_u8);
    end
    orig = double(orig_u8);

    quality   = NaN;
    psnr_val  = NaN;
    file_size = NaN;
    min_diff  = Inf;

    for q = 1:100
        imwrite(orig_u8, temp_file, 'jpg', 'Quality', q);

        dec = double(imread(temp_file));
        mse = mean((orig(:) - dec(:)).^2);
        if mse == 0
            p = Inf;
        else
            p = 10*log10(255^2 / mse);
        end

        d = abs(p - target_psnr);
        if d < min_diff
            info      = dir(temp_file);
            min_diff  = d;
            quality   = q;
            psnr_val  = p;
            file_size = info.bytes;
        end
    end

    if exist(temp_file, 'file')
        delete(temp_file);
    end
end
