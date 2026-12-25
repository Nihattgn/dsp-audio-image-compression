# ELE 474 - Sayısal Sinyal İşleme Projesi 2
## Öngörülü JPEG-Benzeri Gri-Seviye Görüntü Sıkıştırma

Bu proje kapsamında, komşu blokların geri çözülmüş sınır piksellerini kullanan nedensel tahminli ve DCT tabanlı bir görüntü sıkıştırma codec'i (kodlayıcı ve kod çözücü) MATLAB ortamında geliştirilmiştir.

---

### Proje Ekibi
* **Öğrenci 1:** Mohammed Nihad Mahmood Mahmood (No: 231210088)
* **Öğrenci 2:** Eren Öztürk (No: 231201036)
* **Ders:** ELE 474 - Sayısal Sinyal İşleme (DSP)
* **Akademik Dönem:** 2025-2026 Bahar Dönemi
* **Kurum:** TOBB Ekonomi ve Teknoloji Üniversitesi (TOBB ETÜ)

---

### Geliştirme Ortamı ve Bağımlılıklar
* **Kullanılan Dil/Platform:** MATLAB R2020a veya üzeri sürüm önerilir.
* **Gerekli Araç Kutuları (Toolbox):** MATLAB Image Processing Toolbox (görüntü okuma, yazma ve DCT/IDCT işlemleri için).

---

### Dizin Yapısı ve Dosyalar
* **`main.m`:** Projenin ana simülasyon kodudur. Üç test görüntüsü için belirlenen `LAMBDA_GRID` (3, 5, 7, 9, 11, 15, 20) üzerinde arama yapar, her lambda için hedef PSNR'a (35 dB) ulaştıran en iyi ölçek $s$ değerini ikili arama (binary search) ile bulur, standart JPEG ile kıyaslayarak sonuçları `results.csv` tablosuna aktarır.
* **`encoder.m`:** Görüntü matrisini alır; nedensel tahmin, 2B DCT, nicemleme ve RLE/VLC (Dinamik Kanonik Huffman) uygulayarak sıkıştırılmış ikili bit akışı formatında kaydeder.
* **`decoder.m`:** Sıkıştırılmış ikili dosyayı okur; Huffman/RLE çözme, ters nicemleme, 2B IDCT uygulayarak ve tahmini ekleyerek görüntüyü geri çatan (reconstruct).
* **`match_jpeg_psnr.m`:** Yöntem 3 ile elde edilen PSNR kalitesine en yakın sonucu veren standart JPEG kalite parametresini Bulur.
* **`results.csv`:** Proje föyünün Bölüm 7'sinde istenen tüm deneysel sonuçları içeren UTF-8 ve BOM biçimli tablo.
* **`report_long.pdf`:** Projenin tüm matematiksel modellerini, algoritma detaylarını ve sayısal/görsel hata analizlerini içeren 21 sayfalık nihai teknik proje raporu.
* **`report.pdf`:** Föydeki sayfa limitine (Kapak hariç en fazla 3 sayfa) tam uyan, sıkıştırılmış özet teknik rapor.
* **`compressed/`:** Sıkıştırılmış `.bin` uzantılı ikili proje çıktılarının saklandığı dizin.
* **`reconstructed/`:** Geri çözülmüş `.png` formatındaki çıktı görüntülerinin saklandığı dizin.
* **`rapor/` ve `rapor_kisa/`:** Raporların LaTeX kaynak kodlarını barındıran dizinler.

---

### Çalıştırma Adımları
1. Proje klasöründeki test görüntülerinin (`cameraman.png`, `barbara.png`, `boat.png`) kök dizinde bulunduğundan emin olun.
2. MATLAB programını açın ve çalışma dizinini (Current Folder) proje klasörü olarak ayarlayın.
3. MATLAB Komut Satırına (Command Window) aşağıdaki komutu yazıp Enter tuşuna basın:
   ```matlab
   main
   ```
4. Kod, üç test görüntüsü üzerinde otomatik olarak sırasıyla:
    * **Önerilen Yöntem:** Geliştirdiğimiz Nedensel Tahminli, RDO Nicemlemeli ve Dinamik Huffman tabanlı sistem ile PSNR hedefini bulan ikili arama gerçekleştirilir.
    * **Standart JPEG Kıyaslaması:** Eş-kalitede otomatik standart JPEG taraması (match\_jpeg\_psnr) yapılır.
   işlemlerini gerçekleştirecektir.
5. Sonuçlar konsola yazdırılacak ve otomatik olarak güncellenen `results.csv` dosyasına kaydedilecektir. Sıkıştırılmış ikili dosyalar `compressed/`, geri çatılmış görseller ise `reconstructed/` klasöründe üretilecektir.
