function recon_img = decoder(input_path, output_path)
%DECODER  encoder.m'in urettigi ikili dosyadan goruntuyu yeniden olusturur.
%
%   recon_img = decoder(input_path)
%   recon_img = decoder(input_path, output_path)
%
%   Kod cozucu YALNIZCA sikistirilmis dosyayi kullanir. Orijinal goruntuye,
%   kodlayici ara degiskenlerine veya baska bir dis dosyaya erisimi yoktur.
%
%   Donen recon_img ondalikli (double) bir matristir. PSNR olcumu round()
%   sonrasi yapilmalidir; teslim edilen PNG de uint8'e yuvarlanmis halidir.
%   Ikisi ayni olsun diye main.m icinde round(recon_img) kullanilir.

    % ================================================================
    %  BASLIK
    % ================================================================
    fid = fopen(input_path, 'rb', 'b');        % 'b' = big-endian
    if fid < 0
        error('decoder:io', 'Dosya acilamadi: %s', input_path);
    end

    magic = fread(fid, 4, 'char=>char')';
    if ~strcmp(magic, 'PJPG')
        fclose(fid);
        error('decoder:magic', 'Bu dosya PJPG formatinda degil.');
    end

    ver        = fread(fid, 1, 'uint8');       %#ok<NASGU>
    h          = fread(fid, 1, 'uint16');
    w          = fread(fid, 1, 'uint16');
    block_size = fread(fid, 1, 'uint8');
    s          = fread(fid, 1, 'float32');

    if block_size ~= 8
        fclose(fid);
        error('decoder:blocksize', 'Beklenmeyen blok boyutu: %d', block_size);
    end

    [md_sym, md_len] = read_table(fid, 'uint8');
    [dc_sym, dc_len] = read_table(fid, 'uint8');
    [ac_sym_low, ac_len_low] = read_table(fid, 'uint16');
    [ac_sym_high, ac_len_high] = read_table(fid, 'uint16');

    payload = fread(fid, inf, 'uint8')';
    fclose(fid);

    % ================================================================
    %  HAZIRLIK
    % ================================================================
    Q  = quant_matrix(s);
    T  = dct_matrix();
    zz = zigzag_order();

    md_dec = build_decoder(md_sym, md_len);
    dc_dec = build_decoder(dc_sym, dc_len);
    ac_dec_low = build_decoder(ac_sym_low, ac_len_low);
    ac_dec_high = build_decoder(ac_sym_high, ac_len_high);

    rd = br_new(payload);                      % bit okuyucu

    nbr = h / 8;
    nbc = w / 8;

    recon_img = zeros(h, w);
    dcgrid    = zeros(nbr, nbc);               % NICEMLENMIS DC indeksleri
    % ================================================================
    %  BLOK DONGUSU
    % ================================================================
    for br = 1:nbr
        for bc = 1:nbc
            r = (br-1)*8 + 1;
            c = (bc-1)*8 + 1;

            % --- kac aday vardi? Kodlayicidaki mantigin AYNISI ---
            ncand = 1;
            if bc > 1,            ncand = ncand + 1; end
            if br > 1,            ncand = ncand + 1; end
            if br > 1 && bc > 1,  ncand = ncand + 1; end

            % --- tahmin modu ---
            if ncand > 1
                [pred_mode, rd] = decode_symbol(rd, md_dec);
            else
                pred_mode = 0;                 % secenek yoksa bit de yazilmadi
            end

            Qz = Q(zz);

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

            % --- tahmin blogu: kodlayicidaki formullerin BIREBIR AYNISI ---
            has_left = bc > 1;
            has_top  = br > 1;
            if pred_mode == 0
                dc_val = 128;
                if has_left && has_top
                    dc_val = round((sum(recon_img(r:r+7, c-1)) + sum(recon_img(r-1, c:c+7))) / 16);
                elseif has_left
                    dc_val = round(sum(recon_img(r:r+7, c-1)) / 8);
                elseif has_top
                    dc_val = round(sum(recon_img(r-1, c:c+7)) / 8);
                end
                P = ones(8,8) * dc_val;
            elseif pred_mode == 1
                P = repmat(recon_img(r:r+7, c-1), 1, 8);
            elseif pred_mode == 2
                P = repmat(recon_img(r-1, c:c+7), 8, 1);
            elseif pred_mode >= 3 && pred_mode <= 8
                L_mat = repmat(recon_img(r:r+7, c-1), 1, 8);
                U_mat = repmat(recon_img(r-1, c:c+7), 8, 1);
                if pred_mode == 3
                    P = round((L_mat + U_mat) / 2);
                elseif pred_mode == 4
                    J = repmat(1:8, 8, 1); I = repmat((1:8)', 1, 8);
                    P = round(((9-J).*L_mat + (9-I).*U_mat) / 8);
                elseif pred_mode == 5
                    P = round(0.75 * L_mat + 0.25 * U_mat);
                elseif pred_mode == 6
                    P = round(0.25 * L_mat + 0.75 * U_mat);
                elseif pred_mode == 7
                    P = round(0.875 * L_mat + 0.125 * U_mat);
                elseif pred_mode == 8
                    P = round(0.125 * L_mat + 0.875 * U_mat);
                end
            else
                error('decoder:mode', 'Gecersiz tahmin modu: %d', pred_mode);
            end

            [cat, rd] = decode_symbol(rd, dc_dec);
            if cat > 0
                [u, rd] = br_get(rd, cat);
                ddq = value_unoffset(u, cat);
            else
                ddq = 0;
            end
            dcidx          = dcp + ddq;
            dcgrid(br, bc) = dcidx;

            % --- AC katsayilari: Huffman + RLE cozme ---
            flat = zeros(1, 64);
            k    = 2;
            while k <= 64
                if k <= 15
                    [sym, rd] = decode_symbol(rd, ac_dec_low);
                else
                    [sym, rd] = decode_symbol(rd, ac_dec_high);
                end

                if sym == 0                    % EOB: blogun kalani sifir
                    break;
                end
                
                if sym == 240
                    k = k + 16;
                    continue;
                end

                run = floor(sym / 16);
                cat = mod(sym, 16);
                k   = k + run;
                if k > 64
                    error('decoder:overflow', 'AC katsayi tasmasi (blok %d,%d).', br, bc);
                end
                [u, rd]  = br_get(rd, cat);
                flat(k)  = value_unoffset(u, cat);
                k        = k + 1;
            end

            % --- ters zig-zag, ters nicemleme, IDCT, tahmin ekleme, kirpma ---
            Cd      = zeros(8, 8);
            Cd(zz)  = flat .* Qz;
            Cd(1,1) = dcidx * Q(1,1);

            recon_img(r:r+7, c:c+7) = max(0, min(255, P + T' * Cd * T));
        end
    end

    % ================================================================
    %  ISTEGE BAGLI: PNG olarak yaz
    % ================================================================
    if nargin >= 2 && ~isempty(output_path)
        imwrite(uint8(round(recon_img)), output_path);
    end
end


% =========================================================================
%  KOD COZUCU YARDIMCILARI
% =========================================================================

function [sym, len] = read_table(fid, count_type)
%READ_TABLE  Baslıktan (sembol, kod uzunlugu) ciftlerini okur.
%   encoder.m'deki write_table ile birebir eslesir.

    n   = fread(fid, 1, count_type);
    sym = zeros(1, n);
    len = zeros(1, n);
    for i = 1:n
        sym(i) = fread(fid, 1, 'uint16');
        len(i) = fread(fid, 1, 'uint8');
    end
end


function dec = build_decoder(sym, len)
%BUILD_DECODER  Kanonik Huffman icin hizli cozme tablosu kurar.
%
%   Kanonik kodlarin kilit ozelligi: ayni uzunluktaki kodlar ARDISIK
%   sayilardir. Bu sayede agac dolasmak yerine, her uzunluk icin sadece
%   [mincode, maxcode] araligini tutmak yeterlidir.
%
%   Cozme: bit bit okurken kodu bir sayi olarak biriktir; L bit okunduktan
%   sonra sayi o uzunlugun araligina duserse sembol bulunmustur.

    dec.maxlen  = 0;
    dec.syms    = [];
    dec.mincode = [];
    dec.maxcode = [];
    dec.valptr  = [];

    if isempty(sym)
        return;
    end

    % kanonik sira: once uzunluk, esitlikte sembol numarasi
    [~, ord] = sortrows([len(:), sym(:)], [1 2]);
    dec.syms = sym(ord);
    lens     = len(ord);

    maxlen      = max(lens);
    dec.maxlen  = maxlen;
    dec.mincode = zeros(1, maxlen);
    dec.maxcode = -ones(1, maxlen);      % -1 = bu uzunlukta kod yok
    dec.valptr  = zeros(1, maxlen);

    code = 0;
    k    = 1;
    for L = 1:maxlen
        cnt = sum(lens == L);
        if cnt > 0
            dec.valptr(L)  = k;
            dec.mincode(L) = code;
            dec.maxcode(L) = code + cnt - 1;
            k = k + cnt;
        end
        code = (code + cnt) * 2;         % bir sonraki uzunluga kaydir
    end
end


function [sym, rd] = decode_symbol(rd, dec)
%DECODE_SYMBOL  Bit akisindan tek bir Huffman sembolu cozer.

    code = 0;
    for L = 1:dec.maxlen
        [b, rd] = br_getbit(rd);
        code    = code*2 + double(b);
        if dec.maxcode(L) >= 0 && code >= dec.mincode(L) && code <= dec.maxcode(L)
            sym = dec.syms(dec.valptr(L) + code - dec.mincode(L));
            return;
        end
    end
    error('decode_symbol:invalid', 'Gecersiz Huffman kodu (bit akisi bozuk).');
end


function v = value_unoffset(u, c)
%VALUE_UNOFFSET  encoder.m'deki value_offset'in tersi.
%   u >= 2^(c-1) ise deger pozitiftir; degilse negatif ve otelenmistir.

    if u >= 2^(c-1)
        v = u;
    else
        v = u - 2^c + 1;
    end
end


% =========================================================================
%  BIT OKUMA KATMANI  (yalnizca decoder.m'de)
%
%  Kullanim:
%      rd        = br_new(bytes);
%      [v, rd]   = br_get(rd, bit_sayisi);
%      [b, rd]   = br_getbit(rd);
% =========================================================================

function rd = br_new(bytes)
%BR_NEW  uint8 dizisini bit dizisine acar ve imleci basa alir.
%   encoder.m'deki bw_finish ile ayni bit sirasini (MSB once) kullanir.

    n = numel(bytes);
    if n == 0
        rd.bits = false(1, 0);
    else
          b = uint8(bytes(:));            % n x 1
        m = false(n, 8);
        for k = 1:8
            m(:, k) = bitget(b, 9-k) == 1;   % k=1 -> MSB, k=8 -> LSB
        end
        rd.bits = reshape(m.', 1, []);                      % 1 x 8n
    end
    rd.pos = 1;
end


function [value, rd] = br_get(rd, nbits)
%BR_GET  Sabit uzunlukta bir alan okur (MSB once).

    if nbits <= 0
        value = 0;
        return;
    end
    if rd.pos + nbits - 1 > numel(rd.bits)
        error('br_get:eof', 'Bit akisi beklenmedik sekilde bitti (pos=%d).', rd.pos);
    end
    b      = rd.bits(rd.pos : rd.pos + nbits - 1);
    value  = sum(double(b) .* 2.^(nbits-1:-1:0));
    rd.pos = rd.pos + nbits;
end


function [bit, rd] = br_getbit(rd)
%BR_GETBIT  Tek bit okur. Huffman cozmede bit bit ilerlemek icin.

    if rd.pos > numel(rd.bits)
        error('br_getbit:eof', 'Bit akisi beklenmedik sekilde bitti.');
    end
    bit    = rd.bits(rd.pos);
    rd.pos = rd.pos + 1;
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


function codes = canonical_from_lengths(symbols, lengths)   %#ok<DEFNU>
%CANONICAL_FROM_LENGTHS  Kod uzunluklarindan kanonik Huffman kodlari uretir.
%
%   Kod cozucude dogrudan kullanilmaz (build_decoder daha hizli calisir),
%   ancak ORTAK BLOK'un iki dosyada birebir ayni kalmasi icin burada tutulur.
%   Iki dosyanin ayni kanonik sirayi urettigini dogrulamak icin de kullanilir.

    n     = numel(symbols);
    codes = cell(n, 1);

    if n == 0
        return;
    end
    if n == 1
        codes{1} = false;
        return;
    end

    [~, ord] = sortrows([lengths(:), symbols(:)], [1 2]);

    code_val = 0;
    prev_len = lengths(ord(1));

    for k = 1:n
        i = ord(k);
        L = lengths(i);
        if L > prev_len
            code_val = code_val * 2^(L - prev_len);
        end
        codes{i} = (dec2bin(code_val, L) == '1');
        code_val = code_val + 1;
        prev_len = L;
    end
end
