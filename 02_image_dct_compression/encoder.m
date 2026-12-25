function [file_size, recon_out] = encoder(image_path, output_path, s, lambda_scale) %ENCODER  Öngörülü JPEG-benzeri gri-seviye görüntü kodlayıcı.
%
%   file_size = encoder(image_path, output_path, s)
%   file_size = encoder(image_path, output_path, s, lambda_scale)
%
%   Zincir:
%     nedensel tahmin (4 mod) -> residual -> 2B DCT -> sabit global Q ile
%     RD-optimize nicemleme -> zig-zag -> JPEG tarzı run/kategori sembolleri
%     -> kanonik Huffman -> kendi ikili dosya formatı
%
%   Mod seçimi rate-distortion ölçütüyle yapılır:  J = D + lambda * R
%   (SAD ile seçim ölçüldü; dosyayı ~%20 büyüttüğü için kullanılmadı.)
%
%   lambda_scale: RD takas katsayısı. Yalnızca kodlayıcı kararlarını etkiler,
%   bit akışına YAZILMAZ, dolayısıyla görüntü başına serbestçe aranabilir.

    if nargin < 4 || isempty(lambda_scale)
        lambda_scale = 7.0;
    end

    % ------------------------------------------------------------- giriş
    img = double(imread(image_path));
    if size(img, 3) > 1
        img = double(rgb2gray(uint8(img)));
    end
    [h, w] = size(img);
    if mod(h, 8) ~= 0 || mod(w, 8) ~= 0
        error('encoder:size', 'Goruntu boyutlari 8''in kati olmali (%dx%d).', h, w);
    end

    Q      = quant_matrix(s);
    T      = dct_matrix();
    zz     = zigzag_order();
    lambda = lambda_scale * Q(1,1)^2 / 16;

    nbr  = h / 8;
    nbc  = w / 8;
    nblk = nbr * nbc;

    recon  = zeros(h, w);                    % kod cozucunun goreceği goruntu
    dcgrid = zeros(nbr, nbc);                % blok DC'lerinin NICEMLENMIS INDEKSI

    % blok basina saklananlar (3. gecişte yazilacak)
    b_mode  = zeros(1, nblk);
    b_ncand = zeros(1, nblk);
    b_dccat = zeros(1, nblk);
    b_dcval = zeros(1, nblk);
    b_acsym = cell(1, nblk);
    b_acval = cell(1, nblk);
    b_acpos = cell(1, nblk);

    % =================================================================
    %  1. GECIS : mod karari, yeniden catma, sembol toplama
    % =================================================================
    k = 0;
    for br = 1:nbr
        for bc = 1:nbc
            k = k + 1;
            r = (br-1)*8 + 1;
            c = (bc-1)*8 + 1;
            X = img(r:r+7, c:c+7);

            % --- DC ongorucusu (MED) ---
            if br == 1 && bc == 1
                dcp = 0;
            elseif br == 1
                dcp = dcgrid(1, bc-1);
            elseif bc == 1
                dcp = dcgrid(br-1, bc);
            else
                TL  = dcgrid(br-1, bc-1);
                L_p = dcgrid(br, bc-1);
                T_p = dcgrid(br-1, bc);
                if TL >= max(L_p, T_p)
                    dcp = min(L_p, T_p);
                elseif TL <= min(L_p, T_p)
                    dcp = max(L_p, T_p);
                else
                    dcp = L_p + T_p - TL;
                end
            end

            % --- H.264 tarzi Icı (Intra) Tahmin Adayları (Sınır piksellerinden) ---
            has_left = bc > 1;
            has_top  = br > 1;

            dc_val = 128;
            if has_left && has_top
                dc_val = round((sum(recon(r:r+7, c-1)) + sum(recon(r-1, c:c+7))) / 16);
            elseif has_left
                dc_val = round(sum(recon(r:r+7, c-1)) / 8);
            elseif has_top
                dc_val = round(sum(recon(r-1, c:c+7)) / 8);
            end
            cand_mode = zeros(1, 0); cand_P = cell(1, 0);
            cand_mode(end+1) = 0; cand_P{end+1} = ones(8,8) * dc_val;
            if has_left && has_top
                L_mat = repmat(recon(r:r+7, c-1), 1, 8);
                U_mat = repmat(recon(r-1, c:c+7), 8, 1);
                cand_mode(end+1) = 1; cand_P{end+1} = L_mat;
                cand_mode(end+1) = 2; cand_P{end+1} = U_mat;
                cand_mode(end+1) = 3; cand_P{end+1} = round((L_mat + U_mat) / 2);
                J = repmat(1:8, 8, 1); I = repmat((1:8)', 1, 8);
                cand_mode(end+1) = 4; cand_P{end+1} = round(((9-J).*L_mat + (9-I).*U_mat) / 8); % Planar
                cand_mode(end+1) = 5; cand_P{end+1} = round(0.75 * L_mat + 0.25 * U_mat);
                cand_mode(end+1) = 6; cand_P{end+1} = round(0.25 * L_mat + 0.75 * U_mat);
                cand_mode(end+1) = 7; cand_P{end+1} = round(0.875 * L_mat + 0.125 * U_mat);
                cand_mode(end+1) = 8; cand_P{end+1} = round(0.125 * L_mat + 0.875 * U_mat);
            elseif has_left
                cand_mode(end+1) = 1; cand_P{end+1} = repmat(recon(r:r+7, c-1), 1, 8);
            elseif has_top
                cand_mode(end+1) = 2; cand_P{end+1} = repmat(recon(r-1, c:c+7), 8, 1);
            end
            ncand = numel(cand_mode);

            mode_cost = 0;
            if ncand > 1
                mode_cost = 1;               % Huffman'li mod ~1 bit
            end

            % --- adaylar arasinda RD secimi ---
            best_J = inf;
            for t = 1:ncand
                mode_curr = cand_mode(t);
                P  = cand_P{t};
                R  = X - P;
                C  = T * R * T';
                Cz = C(zz);
                Qz = Q(zz);

                flat  = rdoq_block(Cz, Qz, lambda);      % RD-optimize nicemleme

                dcidx = round(C(1,1) / Q(1,1));   % DC nicemleme indeksi
                ddq   = dcidx - dcp;              % DPCM farki (indeks uzerinde)

                [acsym, acval, est, acpos] = pack_block(flat, ddq);
                est = est + mode_cost;

                % yeniden catma: kod cozucunun yapacaginin AYNISI
                Cd      = zeros(8, 8);
                Cd(zz)  = flat .* Qz;
                Cd(1,1) = dcidx * Q(1,1);   % Q'nun tam kati: foydeki Q (*) C_hat formulune uyar
                Xr      = max(0, min(255, P + T' * Cd * T));

                D = sum(sum((X - Xr).^2));
                J = D + lambda * est;

                if J < best_J
                    best_J     = J;
                    best_mode  = cand_mode(t);
                    best_Xr    = Xr;
                    best_dcidx = dcidx;
                    best_ddq   = ddq;
                    best_acsym = acsym;
                    best_acval = acval;
                    best_acpos = acpos;
                end
            end

            % --- kazanani kaydet, geri besle ---
            recon(r:r+7, c:c+7) = best_Xr;
            dcgrid(br, bc)      = best_dcidx;

            b_mode(k)  = best_mode;
            b_ncand(k) = ncand;
            b_dcval(k) = best_ddq;
            b_dccat(k) = value_cat(best_ddq);
            b_acsym{k} = best_acsym;
            b_acval{k} = best_acval;
            b_acpos{k} = best_acpos;
        end
    end

    % =================================================================
    %  2. GECIS : Huffman sozluklerini kur
    % =================================================================
    fmd = zeros(1, 9);
    fdc = zeros(1, 32);        % DC kategorileri  0..31
    fac_low  = zeros(1, 256);  % AC sembolleri    low
    fac_high = zeros(1, 256);  % AC sembolleri    high

    for k = 1:nblk
        if b_ncand(k) > 1
            fmd(b_mode(k) + 1) = fmd(b_mode(k) + 1) + 1;
        end
        fdc(b_dccat(k) + 1) = fdc(b_dccat(k) + 1) + 1;
        sy = b_acsym{k};
        sp = b_acpos{k};
        for t = 1:numel(sy)
            if sp(t) <= 15
                fac_low(sy(t) + 1) = fac_low(sy(t) + 1) + 1;
            else
                fac_high(sy(t) + 1) = fac_high(sy(t) + 1) + 1;
            end
        end
    end

    [md_sym, md_len, md_code] = make_table(fmd);
    [dc_sym, dc_len, dc_code] = make_table(fdc);
    [ac_sym_low, ac_len_low, ac_code_low] = make_table(fac_low);
    [ac_sym_high, ac_len_high, ac_code_high] = make_table(fac_high);

    md_lut = build_lut(md_sym, md_code, 9);
    dc_lut = build_lut(dc_sym, dc_code, 32);
    ac_lut_low = build_lut(ac_sym_low, ac_code_low, 256);
    ac_lut_high = build_lut(ac_sym_high, ac_code_high, 256);

    % =================================================================
    %  3. GECIS : bitleri yaz
    % =================================================================
    bw = bw_new(nblk * 32);

    for k = 1:nblk
        if b_ncand(k) > 1
            bw = bw_putbits(bw, md_lut{b_mode(k) + 1});
        end

        cat = b_dccat(k);
        bw  = bw_putbits(bw, dc_lut{cat + 1});
        if cat > 0
            bw = bw_put(bw, value_offset(b_dcval(k), cat), cat);
        end

        sy = b_acsym{k};
        sv = b_acval{k};
        sp = b_acpos{k};
        for t = 1:numel(sy)
            if sp(t) <= 15
                bw = bw_putbits(bw, ac_lut_low{sy(t) + 1});
            else
                bw = bw_putbits(bw, ac_lut_high{sy(t) + 1});
            end
            cat = mod(sy(t), 16);
            if cat > 0
                bw = bw_put(bw, value_offset(sv(t), cat), cat);
            end
        end
    end

    payload = bw_finish(bw);

    % =================================================================
    %  DOSYAYA YAZ
    % =================================================================
    fid = fopen(output_path, 'wb', 'b');       % 'b' = big-endian
    if fid < 0
        error('encoder:io', 'Dosya acilamadi: %s', output_path);
    end

    fwrite(fid, 'PJPG', 'char');        %  4 B  sihirli sayi
    fwrite(fid, 2,      'uint8');       %  1 B  format surumu
    fwrite(fid, h,      'uint16');      %  2 B  yukseklik
    fwrite(fid, w,      'uint16');      %  2 B  genislik
    fwrite(fid, 8,      'uint8');       %  1 B  blok boyutu
    fwrite(fid, s,      'float32');     %  4 B  global olcek

    write_table(fid, md_sym, md_len, 'uint8');
    write_table(fid, dc_sym, dc_len, 'uint8');
    write_table(fid, ac_sym_low, ac_len_low, 'uint16');
    write_table(fid, ac_sym_high, ac_len_high, 'uint16');

    fwrite(fid, payload, 'uint8');
    fclose(fid);

    d = dir(output_path);
    file_size = d.bytes;               % GERCEK dosya boyutu
    recon_out = recon;
end


% =========================================================================
%  KODLAYICI YARDIMCILARI
% =========================================================================

function q = rdoq_block(Cz, Qz, lambda)
%RDOQ_BLOCK  Rate-distortion optimize nicemleme (yalnizca AC katsayilari).
%   Cz, Qz : zig-zag sirasinda katsayilar ve Q degerleri (1x64)
%
%   Standart round() yalnizca bozulmayi minimize eder, bit maliyetini hic
%   dikkate almaz. Burada her katsayi icin "tutmanin bit maliyeti, kazandirdigi
%   dogruluga deger mi" sorusu J = D + lambda*R ile cevaplanir.
%
%   NOT: Q matrisi DEGISMEZ, global ve sabit kalir. Degisen yalnizca
%   kodlayicinin sectigi tamsayidir. Kod cozucude hicbir degisiklik gerekmez.

    q = round(Cz ./ Qz);

    % --- 1) katsayi bazinda sifirlama ---
    for k = 2:64
        if q(k) == 0
            continue;
        end
        d_keep = (Cz(k) - q(k)*Qz(k))^2;     % tutulursa bozulma
        d_zero = Cz(k)^2;                     % sifirlanirsa bozulma
        r      = 5 + value_cat(q(k));         % yaklasik bit maliyeti
        if d_zero - d_keep < lambda * r
            q(k) = 0;
        end
    end

    % --- 2) EOB konumu optimizasyonu ---
    %  Kuyruktaki katsayilari kesmek, onlarin bitlerini topluca siler.
    %  Sondan geriye tarayip en karli kesme noktasini buluruz.
    last = 0;
    for k = 64:-1:2
        if q(k) ~= 0
            last = k;
            break;
        end
    end
    if last == 0
        return;
    end

    best_gain = 0;
    best_cut  = 0;
    dD = 0;
    dR = 0;
    for k = last:-1:2
        if q(k) ~= 0
            dD = dD + Cz(k)^2 - (Cz(k) - q(k)*Qz(k))^2;
            dR = dR + 5 + value_cat(q(k));
            if lambda*dR - dD > best_gain
                best_gain = lambda*dR - dD;
                best_cut  = k;
            end
        end
    end
    if best_cut > 0
        q(best_cut:64) = 0;
    end
end


function [acsym, acval, est_bits, acpos] = pack_block(flat, ddq)
%PACK_BLOCK  Zig-zag dizisini JPEG tarzi AC sembollerine cevirir.
%   Sembol = run*16 + kategori
%     240 (0xF0) = ZRL  (16 sifir atla)
%       0        = EOB  (blogun kalani sifir)
%
%   est_bits, mod kararinda kullanilan KABA maliyet tahminidir. Gercek Huffman
%   uzunluklari 1. gecis sirasinda henuz bilinmedigi icin sabit bir model
%   kullanilir; deneysel olarak yeterince iyi calistigi olculdu.

    last = 0;
    for i = 64:-1:2
        if flat(i) ~= 0
            last = i;
            break;
        end
    end

    acsym    = zeros(1, 0);
    acval    = zeros(1, 0);
    acpos    = zeros(1, 0);
    est_bits = 3 + value_cat(ddq);        % DC: kod + ek bitler (yaklasik)

    run = 0;
    k_sim = 2;
    for i = 2:last
        v = flat(i);
        if v == 0
            run = run + 1;
            if run == 16
                acsym(end+1) = 240;
                acval(end+1) = 0;
                acpos(end+1) = k_sim;
                est_bits     = est_bits + 8;
                run = 0;
                k_sim = k_sim + 16;
            end
        else
            c = value_cat(v);
            acsym(end+1) = run*16 + c;
            acval(end+1) = v;
            acpos(end+1) = k_sim;
            est_bits     = est_bits + 5 + c;
            k_sim = k_sim + run + 1;
            run = 0;
        end
    end

    if last < 64
        acsym(end+1) = 0;                 % EOB
        acval(end+1) = 0;
        acpos(end+1) = k_sim;
        est_bits     = est_bits + 4;
    end
end


function c = value_cat(v)
%VALUE_CAT  Bir degerin kac bitle yazilacagi (JPEG kategorisi).
%   0 -> 0,  +-1 -> 1,  +-2..+-3 -> 2,  +-4..+-7 -> 3, ...

    if v == 0
        c = 0;
    else
        c = floor(log2(abs(v))) + 1;
    end
end


function u = value_offset(v, c)
%VALUE_OFFSET  Isaretli degeri c bitlik isaretsiz ek bit gosterimine cevirir.
%   Pozitifler dogrudan yazilir; negatifler v + 2^c - 1 ile otelenir.
%   Kod cozucu: u >= 2^(c-1) ise v = u, degilse v = u - 2^c + 1.

    if v > 0
        u = v;
    else
        u = v + 2^c - 1;
    end
end


function lens = huffman_lengths(freq)
%HUFFMAN_LENGTHS  Frekanslardan optimal Huffman kod uzunluklarini uretir.
%   freq(i) = (i-1) sembolunun gorulme sayisi.
%   Donen lens ayni boyuttadir; hic gorulmeyen sembollerde 0 kalir.
%
%   Klasik agac kurma: en kucuk iki dugumu birlestir, kok kalana kadar.
%   Sembol sayisi en fazla 256 oldugundan basit arama yeterlidir.

    n    = numel(freq);
    lens = zeros(1, n);
    idx  = find(freq > 0);
    m    = numel(idx);

    if m == 0
        return;
    end
    if m == 1
        lens(idx) = 1;
        return;
    end

    maxn       = 2*m;
    nodeW      = zeros(1, maxn);
    Lc         = zeros(1, maxn);      % sol cocuk
    Rc         = zeros(1, maxn);      % sag cocuk
    nodeW(1:m) = freq(idx);           % 1..m yapraklar
    active     = 1:m;
    cnt        = m;

    while numel(active) > 1
        [~, o] = sort(nodeW(active));
        a = active(o(1));
        b = active(o(2));
        cnt        = cnt + 1;
        nodeW(cnt) = nodeW(a) + nodeW(b);
        Lc(cnt)    = a;
        Rc(cnt)    = b;
        active(o(1:2)) = [];
        active(end+1)  = cnt;
    end

    % derinlikleri yiginla dolas
    stack = active(1);
    dstk  = 0;
    while ~isempty(stack)
        nd = stack(end);   dd = dstk(end);
        stack(end) = [];   dstk(end) = [];
        if Lc(nd) == 0                          % yaprak
            lens(idx(nd)) = max(1, dd);
        else
            stack(end+1) = Lc(nd);  dstk(end+1) = dd + 1;
            stack(end+1) = Rc(nd);  dstk(end+1) = dd + 1;
        end
    end
end


function [sym, len, code] = make_table(freq)
%MAKE_TABLE  Frekanslardan kanonik Huffman tablosu uretir.
%   sym  : kullanilan semboller (0-tabanli)
%   len  : kod uzunluklari
%   code : bit vektorleri (cell)

    lens = huffman_lengths(freq);
    used = find(lens > 0);
    sym  = used - 1;
    len  = lens(used);
    code = canonical_from_lengths(sym, len);
end


function lut = build_lut(sym, code, n)
%BUILD_LUT  Sembol numarasindan koda dogrudan erisim tablosu.
%   lut{sembol+1} = bit vektoru. Yazma dongusunde arama yapmamak icin.

    lut = cell(1, n);
    for i = 1:numel(sym)
        lut{sym(i) + 1} = code{i};
    end
end


function write_table(fid, sym, len, count_type)
%WRITE_TABLE  Huffman tablosunu baslığa yazar.
%   Kanonik Huffman sayesinde kodlarin kendisi degil, yalnizca
%   (sembol, uzunluk) ciftleri saklanir.

    fwrite(fid, numel(sym), count_type);
    for i = 1:numel(sym)
        fwrite(fid, sym(i), 'uint16');
        fwrite(fid, len(i), 'uint8');
    end
end


% =========================================================================
%  BIT YAZMA KATMANI  (yalnizca encoder.m'de)
%
%  Kullanim:
%      bw    = bw_new(tahmini_bit_sayisi);
%      bw    = bw_put(bw, deger, bit_sayisi);   % sabit uzunluklu alan
%      bw    = bw_putbits(bw, bit_vektoru);     % hazir kod (Huffman vb.)
%      bytes = bw_finish(bw);                   % 8'e tamamla, uint8 dizisi ver
% =========================================================================

function bw = bw_new(est_bits)
%BW_NEW  Bit yazici olusturur.
%   est_bits: tahmini toplam bit sayisi. Yanlis tahmin sorun degildir,
%   tampon gerektiginde otomatik buyur; dogru tahmin sadece hizlandirir.

    if nargin < 1 || isempty(est_bits)
        est_bits = 1024;
    end
    bw.buf = false(1, max(1024, est_bits));   % onceden ayrilmis tampon
    bw.n   = 0;                               % kullanilan bit sayisi
end


function bw = bw_put(bw, value, nbits)
%BW_PUT  Negatif olmayan bir tamsayiyi sabit uzunlukta yazar (MSB once).
%   Deger alana sigmiyorsa HATA verir. Sessiz kirpma yapmaz; bit akisinin
%   bozulup sonradan anlasilmaz hatalara yol acmasini boyle engelleriz.

    if nbits <= 0
        return;
    end
    value = double(value);
    if value < 0 || value ~= floor(value) || value >= 2^nbits
        error('bw_put:range', ...
              'Deger %g, %d bitlik alana sigmiyor (izin verilen: 0..%d).', ...
              value, nbits, 2^nbits - 1);
    end

    bw = bw_grow(bw, nbits);
    bw.buf(bw.n+1 : bw.n+nbits) = (bitget(uint64(value), nbits:-1:1) == 1);
    bw.n = bw.n + nbits;
end


function bw = bw_putbits(bw, bitvec)
%BW_PUTBITS  Hazir bir bit vektorunu oldugu gibi ekler.
%   Huffman kodlari ve kategori ek bitleri icin kullanilir.

    m = numel(bitvec);
    if m == 0
        return;
    end
    bw = bw_grow(bw, m);
    bw.buf(bw.n+1 : bw.n+m) = logical(bitvec(:))';
    bw.n = bw.n + m;
end


function bw = bw_grow(bw, need)
%BW_GROW  Tampon yetmiyorsa kapasiteyi ikiye katlar.
%   Amortize edilmis maliyet O(1); toplam yazma maliyeti O(n) olur.

    cap = numel(bw.buf);
    if bw.n + need > cap
        newcap = max(2*cap, bw.n + need);
        bw.buf(newcap) = false;     % MATLAB tek atamayla diziyi genisletir
    end
end


function bytes = bw_finish(bw)
%BW_FINISH  Bit akisini 8'in katina tamamlayip uint8 dizisine cevirir.
%   Sondaki dolgu bitleri sifirdir. Kod cozucu tam olarak kac blok
%   okuyacagini bildigi icin bu dolgu bitlerini asla okumaz.

    nbits = bw.n;
    pad   = mod(-nbits, 8);                       % 8'e tamamlayan eksik bit
    bits  = [bw.buf(1:nbits), false(1, pad)];
    bytes = uint8( reshape(bits, 8, []).' * (2.^(7:-1:0)).' );
end


% =========================================================================
%  ORTAK BLOK
%  Bu bolum encoder.m ve decoder.m dosyalarinda BIREBIR AYNI olmalidir.
%  Burada bir degisiklik yaparsan diger dosyada da aynisini yap.
% =========================================================================

function Q = quant_matrix(s)
%QUANT_MATRIX  Global olcek katsayisina gore nicemleme matrisi uretir.
%   Foydeki Q = max(1, round(s * Q_base)) formulunu uygular.
%   s < 1 daha yuksek kalite, s > 1 daha dusuk kalite verir.
%   max(1,...) sifira bolmeyi engeller (cok kucuk s degerlerinde gerekli).

    Q_BASE = [ 16  11  10  16  24  40  51  61
               12  12  14  19  26  58  60  55
               14  13  16  24  40  57  69  56
               14  17  22  29  51  87  80  62
               18  22  37  56  68 109 103  77
               24  35  55  64  81 104 113  92
               49  64  78  87 103 121 120 101
               72  92  95  98 112 100 103  99 ];

    Q = max(1, round(s * Q_BASE));
end


function T = dct_matrix()
%DCT_MATRIX  8x8 ortonormal DCT-II donusum matrisi.
%   Ileri donusum : C = T * X * T'
%   Ters donusum  : X = T' * C * T
%   T ortonormal oldugu icin tersi transpozuna esittir.
%
%   T(u,x) = alpha(u) * cos( pi * (2x+1) * u / 16 )   (u,x = 0..7)
%   alpha(0) = sqrt(1/8),  alpha(u>0) = sqrt(2/8)

    u = (0:7)';                                  % 8x1  frekans indisi
    x = (0:7);                                   % 1x8  uzamsal indis
    T = sqrt(2/8) * cos(pi * u * (2*x + 1) / 16);
    T(1, :) = sqrt(1/8);                         % DC satiri
end


function zz = zigzag_order()
%ZIGZAG_ORDER  8x8 blok icin zig-zag tarama sirasini LINEER indeks olarak verir.
%
%   Donen zz, 1x64'luk bir indeks vektorudur:
%       flat  = block(zz);        % 8x8 matris -> 1x64 zig-zag dizisi
%       block = zeros(8);
%       block(zz) = flat;         % 1x64 dizi -> 8x8 matris (ters tarama)
%
%   Boylece ileri ve ters tarama icin ayri tablo tutmaya gerek kalmaz.
%
%   Algoritma: kosegenler (i+j sabit) boyunca ilerlenir. Cift kosegenlerde
%   asagidan yukari, tek kosegenlerde yukaridan asagi taranir.

    zz = zeros(1, 64);
    k  = 0;
    for d = 2:16                        % d = i + j, 8x8 icin 2..16
        i_lo = max(1, d - 8);
        i_hi = min(8, d - 1);
        if mod(d, 2) == 0
            rows = i_hi:-1:i_lo;        % cift kosegen: yukari dogru
        else
            rows = i_lo:i_hi;           % tek kosegen: asagi dogru
        end
        for i = rows
            j = d - i;
            k = k + 1;
            zz(k) = (j - 1) * 8 + i;    % MATLAB sutun-oncelikli lineer indeks
        end
    end
end


function codes = canonical_from_lengths(symbols, lengths)
%CANONICAL_FROM_LENGTHS  Kod uzunluklarindan kanonik Huffman kodlari uretir.
%
%   codes{i}, symbols(i) sembolune karsilik gelen mantiksal bit vektorudur.
%   Cikti sirasi girdi sirasiyla aynidir.
%
%   Kanonik Huffman'in anlami: kodlar yalnizca UZUNLUKLARDAN yeniden
%   uretilebilir. Bu sayede bit akisinin basligina kodlarin kendisini degil,
%   sadece (sembol, uzunluk) ciftlerini yazmak yeterli olur.
%
%   Kural: once uzunluga, esitlikte sembol numarasina gore sirala; koda 0'dan
%   basla, her sembolde 1 artir, uzunluk arttiginda farki kadar sola kaydir.

    n     = numel(symbols);
    codes = cell(n, 1);

    if n == 0
        return;
    end
    if n == 1
        codes{1} = false;               % tek sembol varsa 1 bitlik '0' yeter
        return;
    end

    [~, ord] = sortrows([lengths(:), symbols(:)], [1 2]);

    code_val = 0;
    prev_len = lengths(ord(1));

    for k = 1:n
        i = ord(k);
        L = lengths(i);
        if L > prev_len
            code_val = code_val * 2^(L - prev_len);   % sola kaydir
        end
        codes{i} = (dec2bin(code_val, L) == '1');     % logical bit vektoru
        code_val = code_val + 1;
        prev_len = L;
    end
end
