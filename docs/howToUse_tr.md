# BEDMAP nasıl kullanılır

> [!WARNING]
> **BEDMAP tıbbi cihaz değildir; klinik kullanım için değildir.** Bir hastanın tedavisine ilişkin hiçbir kararda
> kullanılmamalıdır. Kullanmadan önce [`DISCLAIMER.md`](../DISCLAIMER.md)'yi okuyun.

Bu rehber, indirmeden sonuç tablosuna kadar adım adım gider. Görüntüler pencerenin Windows'taki hâlidir; macOS ve
Linux'ta pencere çerçevesi dışında aynıdır. BEDMAP'in neyi hesapladığı ve nasıl doğrulandığı
[README](../README.md)'dedir (İngilizce).

Görüntülerdeki planlar herkese açık ya da sentetiktir: P-002 - P-005 planları The Cancer Imaging Archive'ın
Vestibular-Schwannoma-SEG koleksiyonundandır (Shapey ve ark. 2021, doi:[10.7937/TCIA.9YTJ-5Q73](https://doi.org/10.7937/TCIA.9YTJ-5Q73),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); görüntülerdeki dozları BEDMAP bu planlardan hesapladı).
P-001'in üç fraksiyonu sentetiktir, bu rehber için uyduruldu. Tarihler çizgiyle, veri klasörü `DEMO` olarak gösterilir.

English: [howToUse.md](howToUse.md).

1. [Kurulum](#1-kurulum)
2. [Verinin hazırlanması](#2-verinin-hazırlanması)
3. [Veri: planların listesi](#3-veri-planların-listesi)
4. [Ayarlar](#4-ayarlar)
5. [Çalıştır](#5-çalıştır)
6. [Sonuçlar](#6-sonuçlar)
7. [Seanslar: fraksiyonlar, evreler ve tekrar tedaviler](#7-seanslar-fraksiyonlar-evreler-ve-tekrar-tedaviler)
8. [DICOM RT uyumu](#8-dicom-rt-uyumu)
9. [Çıktı: istatistik için tek tablo](#9-çıktı-istatistik-için-tek-tablo)
10. [Komut satırı](#10-komut-satırı)
11. [Bir şey ters gittiğinde](#11-bir-şey-ters-gittiğinde)

## 1. Kurulum

### 1.1 Python

[python.org](https://www.python.org/downloads/)'dan Python 3.11 ya da daha yenisini kurun (BEDMAP 3.14 ile
denendi). Kurulumun varsayılanlarını değiştirmeyin: pencerenin ihtiyaç duyduğu Tk bunların içindedir.

- **Windows:** python.org kurulumu ya da Microsoft Store'daki Python.
- **macOS:** python.org kurulumu. Homebrew Python'u da olur, `brew install python-tk` ile birlikte.
- **Linux:** dağıtımın Python 3.11 ya da yenisi, Tk ve venv paketleriyle; Debian ve Ubuntu'da:
  `sudo apt install python3-tk python3-venv`.

### 1.2 BEDMAP ve BEDROCK yan yana

BEDMAP, [BEDROCK](https://github.com/wolfsWord-labs/BEDROCK) (tüm sürümler: doi:[10.5281/zenodo.25533111](https://doi.org/10.5281/zenodo.25533111)) olmadan BED hesaplamaz: BEDROCK aynı denklemin ayrı bir
uygulamasıdır ve her çalıştırma ona karşı denetlenir. İkisini de indirin (GitHub'da *Code*, *Download ZIP*, sonra
açın; ya da `git clone`) ve iki klasörü seçtiğiniz bir klasörün içine yan yana koyun:

```
Programs/
  BEDMAP-main/
  BEDROCK-main/
```

Klasör adları GitHub'ın verdiği gibi (`BEDMAP-main`, `BEDROCK-main`) kalabilir ya da `BEDMAP` ve `BEDROCK` diye
kısaltılabilir.

### 1.3 Paketler: venvCreator

BEDMAP ve BEDROCK bazı Python paketlerine ihtiyaç duyar (numpy, scipy, pandas, pydicom, matplotlib, wgpu ve birkaçı
daha, yaklaşık 0,4 GB). `venvCreator` bunları ikisi için bir kez, iki klasörün yanındaki `Programs/.venv` sanal
ortamına kurar:

- **Windows:** `BEDMAP-main` içindeki `venvCreator.bat`'a çift tıklayın (ya da `BEDROCK-main` içindekine; hangisi
  olursa olsun ikisini de kurar).
- **macOS:** `venvCreator.command`'a çift tıklayın. macOS internetten inen dosyayı açmayı reddederse sağ tıklayıp
  *Aç*'ı seçin ve bir kez onaylayın.
- **Linux:** bir terminalde, `BEDMAP-main` içinde `sh venvCreator.sh`.

Bir pencere ilerlemeyi gösterir; birkaç dakika sürer ve internet gerektirir. `Done: ...\Programs\.venv` ile biter.
Paketleri güncellemek istediğinizde yeniden çalıştırın.

> **Kendi sanal ortamınız ya da tercih ettiğiniz bir Python mı var?** `venvCreator`'ı atlayın. Paketleri oraya kurun
> (iki klasörün her birinde `pip install -r requirements.txt`) ve BEDMAP'i ya o ortamdan başlatın ya da o Python'u
> pencerede bir kez seçin (Ayarlar, *Başlatıcıların Python'u*, [4.1](#41-sekmenin-üstü)).

### 1.4 BEDMAP'i açın

- **Windows:** `BEDMAP.bat`'a çift tıklayın.
- **macOS:** `BEDMAP.command`'a çift tıklayın (ilk seferde yukarıdaki gibi sağ tık, *Aç*). Onunla açılan Terminal
  penceresi küçültülebilir.
- **Linux:** ilk sefer terminalden, `BEDMAP-main` içinde `sh BEDMAP.sh`. BEDMAP kendini uygulamalarınız arasına
  eklemek isteyip istemediğinizi sorar; *Evet* deyin, bundan sonra uygulama listesinden ya da dock'tan açın.

Başlatıcılar `Programs/.venv`'i kendileri bulur. İlk açılış birkaç saniye sürer.

### 1.5 BEDROCK'u denetleyin

*Ayarlar* sekmesinin en altında, *BEDROCK* başlığı altında yeşil bir satır `bulundu:` ve BEDROCK'un yolunu yazar.
`bulunamadı` yazıyorsa *BEDROCK klasörü*'nün yanındaki *Seç...*'e basın, BEDROCK klasörünü seçin ve *Ayarları
kaydet*'e basın.

![BEDROCK bulundu](images/tr/bedrock.png)

## 2. Verinin hazırlanması

### 2.1 TPS'den ne dışa aktarılır

Her plan için:

| ne | nasıl | ne için gerekli |
|---|---|---|
| arşiv, `.lgp` | TPS'nin hasta arşivi dışa aktarımı | doz ve BED: atışlar, süreler, sektörler, kafatası, görüntüler |
| DICOM-RT dışa aktarımı | planın RTPLAN, RTDOSE ve RTSTRUCT'ı, bir klasöre | yapı istatistikleri, TPS dozuyla karşılaştırma |

Doz ve BED haritaları için arşiv tek başına yeterlidir; arşiv yoksa [2.4](#24-arşiv-olmadan). Yapı istatistikleri (her hedef ya da risk organı için)
RTSTRUCT'ı, TPS'yle karşılaştırma RTDOSE'u gerektirir. Mümkünse anonimleştirilmiş planları dışa aktarın;
BEDMAP hastaları takma adlarla listeler, ama dosya adları, plan adları ve açıklamalar yine de kimliklerini
belli edebilir; diskteki dosyalar da TPS'nin içine yazdıklarını taşımaya devam eder.

### 2.2 Adlar

BEDMAP hastaları, seansları ve takip görüntülerini hasta kimliğinden (her dışa aktarımda değişebilir) değil,
**dosya ve klasörlere verdiğiniz adlardan** ayırır:

```
<kod>-<etiketler>
```

Kod sizin hasta kodunuzdur; asla bir ad ya da kimlik numarası değil. Etiketler planın hangi tedavi, evre ya da
fraksiyon olduğunu söyler:

| dosya ya da klasör | anlamı |
|---|---|
| `ALPHA-t1.lgp` | ALPHA hastasının 1. tedavisinin arşivi |
| `ALPHA-t1/` | o planın DICOM-RT dışa aktarımı |
| `ALPHA-t2.lgp` | yıllar sonra ikinci bir tedavi |
| `BRAVO-t1-s1.lgp`, `BRAVO-t1-s2.lgp` | hacim evreli bir tedavinin 1. ve 2. evresi |
| `CHARLIE-t1-f1.lgp` ... `CHARLIE-t1-f3.lgp` | her biri kendi arşivinde üç fraksiyon |
| `ALPHA-m1/` | bir takip MR'ı (DICOM serilerinin klasörü) |

Eksik etiket 1 demektir (`ALPHA.lgp`, `ALPHA-t1-s1-f1`'dir). Kuralların tamamı README'de,
[Naming files and folders](../README.md#naming-files-and-folders).

### 2.3 Tek veri klasörü

Hepsini bir klasöre koyun; alt klasörler olabilir:

```
VERI/
  ALPHA-t1.lgp
  ALPHA-t1/        RTPLAN, RTDOSE, RTSTRUCT
  BRAVO-t1-f1.lgp
  BRAVO-t1-f1/
  BRAVO-t1-f2.lgp
  ...
```

Bir de **çıktı klasörü** seçin: veri klasörünün dışında, yeri olan bir diskte. Plan ve profil başına yaklaşık
0,03-0,1 GB, DICOM RT Dose dosyalarıyla 0,45 GB daha.

### 2.4 Arşiv olmadan

Bir planın arşivi paylaşılamıyorsa, DICOM-RT dışa aktarımı tek başına da çalışır; yeter ki yanındaki küçük bir tablo
her atışın her sektörünün kolimatörünü versin (dışa aktarımda bu bilgi yok). Değerleri TPS'nin atış listesinden,
RTPLAN dosyasının adına `sectors` eklenmiş bir CSV dosyasına yazın (`RP_plan.dcm`'nin yanına `RP_plan.sectors.csv`):

```
beam,sector1,sector2,sector3,sector4,sector5,sector6,sector7,sector8,x,y,z
1,8,8,16,8,0,8,8,8,102.7,100.0,94.8
2,4,4,4,4,4,4,4,4,100.9,92.9,96.2
```

- `beam`: RTPLAN'daki ışın numarası (atış); `sector1` ... `sector8`: 4, 8 ya da 16 mm, kapalı sektör için 0.
- `x`, `y`, `z` (atışın Leksell koordinatları) isteğe bağlıdır ama yazmaya değer: çerçeveyi yerine koyarlar. Atışlar
  çerçevenin dönüşünü vermeye yetmeyecek kadar az ya da birbirine yakınsa BEDMAP planlama MR'ındaki işaretleyici
  çubuklarını ölçer; Veri sekmesinde **Çerçeveleri denetle** düğmesi çıkar: MR'ın üç kesitinde halkalar bulunan
  çubukları gösterir, iki yanda da parlak çubuk noktalarının üstüne oturmalıdır. Onaylayın ya da reddedin; o zamana
  kadar plan bekler.
- `order` sütunu (1, 2, ...) RTPLAN sırası uygulanan sıra değilse uygulama sırasını verir.
- Kafa, RTSTRUCT'taki `*Skull`'dur. O yoksa adında `ssi` geçen bir tablo TPS'nin kafatası ölçümlerini verir:
  `ring,column,radiusMm`; ring 0 tepe noktası, 1-4 aşağıya doğru halkalar, column her halkada 0-7 (bunun için
  sektör tablosunda `x`, `y`, `z` gerekir).

```
VERI/
  DELTA-t1/        RTPLAN, RTDOSE, RTSTRUCT, planlama MR'ı, RP_plan.sectors.csv
  DELTA-m1/        bir takip MR'ı
```

Veri sekmesinde plan "DICOM-RT dışa aktarımı, arşivsiz" olarak görünür. Arşiv, kalibrasyon doz hızını verir ve bu
değer tedavi gününe bozundurulur; arşiv yoksa doz hızı RTPLAN'ın odak doz hızlarından, sektör tablosundaki
yerleşimlerle geriye doğru bulunur. Bu yüzden çalıştırmanın odak kontrolü atışları birbiriyle karşılaştırır: ötekilerden çok ayrılan bir atış çoğu zaman o
satırdaki bir yazım hatasıdır. Takip MR'ı dışa aktarımdaki planlama MR'ına çakıştırılır (SimpleITK). Ayrıntılar
README'de, [Running without the archive](../README.md#running-without-the-archive).

Bir planın arşivi de varsa tablo listelenir ama kullanılmaz. Ayarlar, *Dışa aktarımın yanındaki tablolar*, "tablolar,
arşivin yerine" seçeneği onları yine de kullanır; bir deneme için (örneğin başka bir sektör düzeni ya da uygulama
sırası).

## 3. Veri: planların listesi

![Veri sekmesi](images/tr/data.png)

1. **Veri klasörü** ve **Çıktı klasörü**: her birinde *Seç...* (*Aç* klasörü dosya yöneticisinde gösterir).
2. **Envanteri çıkar**: BEDMAP veri klasörünün altındaki bütün arşivleri ve DICOM dosyalarını okur ve planları
   listeler. Birkaç saniyeden birkaç dakikaya kadar sürer; liste çıktı klasöründe (`inventory/`) saklanır ve
   *Envanteri yeniden oku* bir dahaki sefere onu geri okur.
3. Her satır bir plandır: takma adı (`P-001`), arşiv, planın TPS'deki durumu, atışlar, ışınlama süresi,
   kolimatörler, kafa modeli (*Kafatası*), RTPLAN ve RTDOSE dışa aktarımlarının bulunup bulunmadığı, TPS'nin doz
   algoritması ve *Uyarılar* (bakılması gerekenler). *Yapılar*, *Takip / seans MR* ve *Seans* sütunları için
   sağa kaydırın.
4. Çalıştırılacak planları işaretleyin: *Çalıştırılabilirleri seç* çalıştırılabilen her planı işaretler.

Takma adlarla hasta kimlikleri arasındaki bağlantı bir kez `ÇIKTI/inventory/pseudonyms.csv`'ye yazılır. Bu dosya
takma adların anahtarıdır. `inventory/` veri yollarını, arşiv dosya adlarını, planlama sisteminin serbest metnini ve
DICOM UID'lerini de listeler; planın anahtarı da çalıştırma klasörünün adında geçer: **bir çıktı klasörünü
paylaşmadan önce `inventory/` klasörünün tamamını çıkarın ve çalıştırma klasörlerinin adlarına bakın.**

### 3.1 Yapılar

Bir planın *Yapılar* hücresine tıklamak, yapılarını TPS'deki ad ve tipleriyle açar. Planlama sistemindeki bir
hatayı burada düzeltin (tipi risk organı olarak girilmiş bir hedef, dışarıda bırakılacak bir yapı): roller hangi
yapıların hedef sayılacağını (hedef dışı V12, konformite indeksleri) ve hangilerinin sonuçlarda görüneceğini belirler.
*Plandaki hâline dön* değişikliklerinizi geri alır. Çıktı sekmesi değiştirilen rolü ya da hedef numarasını yeni bir
çalıştırma gerekmeden hemen kullanır; çalıştırmanın kendi dosyaları (rapor, DVH, yapı istatistikleri) bir sonraki
çalıştırmaya kadar çalıştırmadaki rolleri korur. Çalıştırmada dışarıda bırakılan bir yapı ancak yeni bir
çalıştırmayla geri gelir.

*Slot (renk)* sütunu her yapının slotunu (`tgt1`, `oar2`, `skull` ...: planın hedefleri, risk organları ya da tanımsız
yapıları arasındaki yeri) ve rengini gösterir; renk her planda aynıdır (Ayarlar, *Yapı renkleri*). *0,25 mm* kutusu
(hedefler ve risk organları) yapının istatistiklerini ayrıca konturunun içindeki 0,25 mm aralıklı noktalarda da hesaplar;
sonuçlarda ikinci bir satır olur, `<ad> (0.25 mm)`: koklea gibi küçük yapılar için. Seçim her planda o slot için geçerlidir
ve ayarlarla kaydedilir.

![Bir planın yapıları](images/tr/structures.png)

### 3.2 Kafa modeli

*Kafatası* hücresi doz motorunun hangi kafa modelini kullandığını gösterir: TPS dışa aktardıysa RTSTRUCT'taki
`*Skull` yapısı, yoksa arşivde saklanan kafatası ölçümleri. İkisi de varsa varsayılan *otomatik*tir: `*Skull`
kullanılır; ışınlar kafaya son konturunun üstünden giriyorsa (dışa aktarım yalnız görüntü serisinin kesitlerini
kapsar) kafatası ölçümleri alınır. Tıklayarak seçebilirsiniz.

### 3.3 Seanslar

*Seans ağacı…* BEDMAP'in her hastanın planlarını adlardan okuyarak tedavi, evre ve fraksiyona nasıl yerleştirdiğini
gösterir. Toplamları [7. bölüm](#7-seanslar-fraksiyonlar-evreler-ve-tekrar-tedaviler) anlatır.

![Seans ağacı](images/tr/sessionTree.png)

## 4. Ayarlar

![Ayarlar sekmesi](images/tr/settings.png)

### 4.1 Sekmenin üstü

- **Görünüm:** açık ya da koyu.
- **Yapı renkleri:** her slotun rengi (kafatası, SSI kafatası modeli, hedef 1 ..., risk organı 1 ..., tanımsız 1 ...);
  her planda aynı: Kesitler ve DVH sekmelerinde, yapı görünümünde ve plan raporunda.
- **Başlatıcıların Python'u:** `BEDMAP.bat`, `BEDMAP.command` ve `BEDMAP.sh`'ın pencereyi hangi Python'la açacağı.
  `venvCreator`'dan sonra *buldukları ilk Python*'da bırakın. *Bunu kullan* şu an açık pencerenin Python'unu
  saklar; *Seç…* bir `python` dosyası seçer; *Temizle* varsayılana döner.

### 4.2 Tek ışın profilleri

Doz motoru tek bir ışının doz profiline ihtiyaç duyar ve yayımlanmış ölçümler bunda ayrışır; her profil
`profiles/` içinde bir dosyadır ve işaretlenen her profil kendi sonucunu verir.

- **physicsTmr10** (varsayılan): Co-60 kaynaklarından ve EGSnrc su çekirdeğinden hesaplanan ışınlar, TPS'nin ışın
  modelinde; ışın dışı doz her ışın boyunca değişir, doz cildin altındaki ilk 5 mm'de birikir.
- **physicsTps**: aynı tablolar, TPS'nin dışa aktarılan dozlarının biçiminde (birikim yok; planlama sisteminin hesap
  matrisleri). TPS'nin RTDOSE'uyla karşılaştırma açıkken işaretli kalır: diğer profiller TPS'ye onun üzerinden
  karşılaştırılır. RTDOSE'un hesap matrisleri dışında kaba ızgarada dışa aktarılıp aktarılmadığı RTDOSE'un kendisinden
  okunur (çalıştırmanın kaydında yazar); `--coarseExport` ya da `--fineExport` bunu belirler.
- **pksTmr10**: her ışın kafada konvolüsyonla hesaplanır; en fiziksel doz, NVIDIA GPU'da plan başına yaklaşık
  2 dakika.
- **microDiamondDerived** ve **filmDerived** duyarlılık içindir: bir sonucun tek ışın profiline ne kadar bağlı
  olduğunu gösterir.
- **gp** bir profil değildir: TPS'nin kendi dozunu (RTDOSE) olduğu gibi, motor ve BED olmadan okur; böylece
  TPS'nin sayıları Çıktı tablosunda BEDMAP'inkilerin yanında durur.

### 4.3 BED sabitleri ve uygulama

Varsayılanlar radyocerrahi BED literatürünün (sıçan omuriliğinde ölçülen alfa/beta 2,47 Gy ve iki onarım yarı ömrü,
Pop 2000) ve BEDROCK'un değerleridir. Atışlar arasındaki ara ve uygulama sırası BED'i değiştirir, çünkü doku aralarda onarır. Çalışmanız
başka değerler gerektirmiyorsa olduğu gibi bırakın; kullanılan sabitler her sonuca yazılır.
Atışlar arasındaki ara varsayılan olarak 3,5 s'dir (masa ve kolimatörler aynı anda hareket eder). Uygulama sırası
*otomatik* sırayla şunları alır: bir sıra tablosu (sektör tablosunun `order` sütunu ya da arşivin yanında
`<arşiv adı>.order.csv`; sütunları `plan`, `shot`, `order`, protokolün Run-Step listesinden doldurulur;
`python tools/tablesTemplate.py ARŞİV.lgp` boş bir tablo yazar), dışa aktarıldıysa RTPLAN'ın sırası, yoksa en alttaki
atıştan başlayıp hep en yakınına giden sıra. Arşiv uygulama sırasını tutmaz; RTPLAN ya da sıra tablosu olmadan sıra
bir yaklaşımdır ve özet bunu belirtir.
Altındaki *Dokular*, başka sabitler isteyen yapılar için dört sabitin adlandırılmış takımlarını tutar (örneğin alfa/beta
10 Gy ile bir metastaz): *Ekle...* yukarıdaki değerlerden başlar. *Hedeflerin dokusu* ve *Risk altındaki organların
dokusu* o roldeki her yapıya dokusunu verir; tek bir yapı kendi dokusunu yapı tablosunda alır (Veri sekmesi, yapı
sütunu, *Doku*). BED haritası ve kafatası yukarıdaki değerlerle kalır; bir yapının istatistikleri, SFED'i ve BEDRx'i
kendi dokusuyla hesaplanır.
*Diğer uygulama sıralarını karşılaştır* (varsayılan olarak kapalı) öteki sıraların BED'ini de hesaplar: özet voksel
medyanındaki değişimi verir, Kesit sekmesi her sıranın BED'ini ya da seçilen sıraya göre değişimini (%) gösterir.
Çalıştırmayı uzatır.

### 4.4 Geometri, hesap ve çıktılar

Aşağı kaydırınca: ızgara, atış çevresindeki erişim, GPU, gamma ölçütleri, aynı anda çalışan plan sayısı, bellek
kullanımı ve *Tam düşük doz kontrolü (araştırma)*: kapalı bırakın. İşaretlenirse doz, altındaki alt sınıra kadar (en
yüksek dozun %1'i) her RTDOSE vokselinde, atışlara uzaklığa bakmadan da hesaplanır, doz haritasında saklanır ve TPS'yle
doz bandı bandı karşılaştırılır: yalnız araştırma ve motorun stres testleri içindir, çok daha yavaştır ve büyük dosyalar
yazar; turuncu bir not bunu söyler, *Çalıştır* da önce sorar.
*Leksell ızgara vokseli* (RTDOSE ızgarası olmadan Leksell kutusunda çalışan planlar): *otomatik*, planın en küçük
hedefi 4 cm³'ün altındaysa 0,5 mm, değilse 1 mm alır; 1 mm'lik vokselde birkaç cm³'lük bir hedefin hacmi ve en düşük
dozu yüzde birkaç sapar. 0,5 mm yaklaşık sekiz kat uzun sürer. GPU yoksa *CPU'da doz* hızlı bir mod sunar (tek duyarlık, kafa giriş noktası 2 mm'lik ızgarada):
bilgisayara göre 1,3-2 kat daha çabuk, varsayılan olarak kalan referans modun %0,01'i içinde. *Atışların saklanan dozlarından*: bir çalıştırma
her atışın dozunu sakladıysa (aşağıda, Çıktılar) bu planların bir sonraki çalıştırması BED'i, yapıları ve çıktıları bu sayfanın
BED ayarlarıyla (alfa/beta, onarım yarı ömürleri, atışlar arası süre, sıra) ondan yeniden hesaplar: motorsuz ve tam bir
çalıştırmanın sayılarıyla. Sonra çıktılar (DICOM RT Dose dosyaları: varsayılan olarak kapalı, Sonuçlar sekmesinden sonradan da
yazılır; etkileşimli rapor; 3D Slicer için NRRD hacimleri; her atışın dozu: saklanmaz, BED'in hesaplandığı yerde ya da dozun
hesaplandığı her yerde; dosyalarda hastanın nasıl adlandırılacağı;
sıkı doz ve BED haritaları), bildirimler ([5](#5-çalıştır)) ve BEDROCK klasörü.

![Ayarlar, alt kısım](images/tr/settings2.png)

**Ayarları kaydet** onları bir sonraki açılış için saklar; *Dosyaya kaydet...* ve *Dosyadan yükle...* bir çalışmanın
ayar takımını saklar.

## 5. Çalıştır

![Çalıştır sekmesi](images/tr/run.png)

1. **Seçili planları çalıştır** Veri sekmesinde işaretli her planı, işaretli her profille çalıştırır.
2. Günlük her planın her adımını gösterir; alttaki satır kalan süreyi tahmin eder. Bir plan GPU'da bir ile birkaç
   dakika arası sürer, CPU'da daha uzun.
3. **Güvenli durdur** o an hesaplanan planların bitmesini bekler, yeni plan başlatmaz; biten her plan saklanır.
   **Hemen durdur** çalıştırmayı, başlattığı bütün süreçlerle birlikte hemen bitirir (onaydan sonra); bitmemiş bir
   plan sonra yeniden hesaplanır. **Devam et** son çalıştırmanın planlarını aynı ayarlarla, hesaplanmış olanları
   atlayarak yeniden çalıştırır ve önce kaç plan kaldığını söyler; pencere kapatılıp açıldıktan sonra da çalışır.
   Komut satırında güvenli durdurma, çıktı klasörüne konan bir `stop.request` dosyasıdır (çalıştırma 3 çıkış koduyla
   biter); sürdürmek, aynı komutu `--skipDone` ile çalıştırmaktır.
4. **Onay bekleyen çakıştırma** ve **Çakıştırmaları kontrol et** seans toplamlarının çakıştırmalarını açar
   ([7](#7-seanslar-fraksiyonlar-evreler-ve-tekrar-tedaviler)).

**Bildirimler** (Ayarlar, en altta) her şey bittiğinde ya da BEDMAP'in size ihtiyacı olduğunda (onaylanacak
çakıştırmalar) telefonunuza [ntfy](https://ntfy.sh) üzerinden mesaj gönderir: ntfy uygulamasını kurun, kendinize ait
bir konuya abone olun (örneğin `bedmap-adiniz`) ve aynı konuyu oraya yazın; *Dene* bir mesaj gönderir. Mesajlarda
ad yoktur, yalnız sayılar bulunur: bir ntfy.sh konusunu, adını bilen herkes okuyabilir.

## 6. Sonuçlar

Her çalıştırma bir `ÇIKTI/plans/<takma ad>_<plan>__<profil>/` klasörü yazar. *Sonuçlar* sekmesi bunları gösterir.

### 6.1 Özet

![Bir planın özeti](images/tr/summary.png)

Soldan bir plan seçin. *Özet* planı (atışlar, ışınlama süresi, uygulama sırası), en yüksek doz, BED ve SFED'i,
12 Gy üstündeki hacimleri, BED ve SFED düzeylerini ve **TPS'yle karşılaştırmayı** listeler: bantlardaki doz
farkı, %50 izodozun Dice'ı ve gamma geçme oranları. Özetteki bir uyarı neye bakılması gerektiğini söyler.

### 6.2 Yapılar

![Bir planın yapı tablosu](images/tr/structureTable.png)

Her yapı için bir satır: rol, hacim ve dozun, BED'in ve SFED'in ortalaması, en küçüğü, en büyüğü, D98 ve D2'si.
Doz, planlama sistemininkiyle çok yakın; ama bir yapının hacmi ve kenarındaki istatistikler TPS'in raporundan biraz
farklı olabilir, çünkü iki program da yapıyı konturlarından (kafayı da SSI yarıçaplarından) kendi yoluyla kurar. En
düşük doz kenardaki tek bir vokseldir; ızgaranın ve çizimin hangi vokselleri içine alıp dışarıda bıraktığına bağlıdır
(elle yapılan çizimde de böyledir), bu yüzden yüzde birkaç farklı çıkabilir: karşılaştırmada D98'i kullanın.
*Seçili satırları kopyala* ve *Tüm tabloyu kopyala* (sağ tık) bir hesap tablosuna yapıştırır.

### 6.3 DVH, BED ve SFED histogramları

![DVH](images/tr/dvh.png)

İşaretli yapıların doz, BED ve SFED hacim histogramları. Bir değer yazın ya da bir grafiğe tıklayın: o düzeydeki
hacimler okunur.

### 6.4 Kesitler

![Kesitler](images/tr/slices.png)

Aksiyel, koronal ve sagittal kesitlerde doz, BED ya da SFED; yapılar (*Yapılar* menüsü) ve yazdığınız düzeyde bir
izodoz çizgisi (beyaz) ile. *Maksimuma git* en sıcak voksele gider; tekerlek yakınlaştırır, sürüklemek kaydırır.
*MR altlığı* planlama görüntülerini ya da çakıştırılmış bir takip MR'ını renk katmanının altına koyar. *PNG kaydet…*
görünümü saklar.

### 6.5 Rapor ve dosyalar

*Raporu aç* `report.html`'i tarayıcıda açar: aynı tablolar ve histogramlar, etkileşimli; saklamak ya da göndermek
için. Rapor ayrıca her hedefin reçete izodozundaki BED'i gösterir: aynı reçete dozu, atışların payı ve zamanı
farklı olduğu için yüzeyin farklı yerlerinde farklı BED'dir (%5, %50 ve %95 değerleri ve yayılım). Raporun dili çalıştırma sırasındaki pencerenin dilidir (aşağıdaki örnek İngilizce).

![Rapor](images/tr/report.png)

*Klasörü aç* sonuç klasörünü gösterir. İçinde `summary.json`, `structures.csv`, `dvh.csv`, haritalar
(`dose.sparse.npz`, `bed.sparse.npz`; `tools/mapFiles.py full` bunları `dose.npy`, `bed.npy` olarak yazar) ve
seçildiyse ya da *DICOM RT Dose yaz* ile yazıldıysa dozun, BED'in ve SFED'in DICOM RT Dose dosyaları bulunur; bunlar bir planlama sisteminde ya da
DICOM görüntüleyicide planlama görüntülerinin üzerinde açılır (BED ve SFED verilen değil, etkin doz olarak
işaretlidir).

## 7. Seanslar: fraksiyonlar, evreler ve tekrar tedaviler

Bir hastanın birden fazla planı varsa (evreler, fraksiyonlar, ikinci bir tedavi), BEDMAP her planı ayrı çalıştırır,
sonra onları voksel voksel, ilk planın Leksell çerçevesinde toplar:

1. Arşivleri etiketleriyle adlandırın ([2.2](#22-adlar)) ya da planları Veri sekmesinin *Seans* sütununda elle
   yerleştirin. *Seans ağacı…* sonucu gösterir.
2. Planları (hepsini) çalıştırın.
3. Planlar planlama görüntülerinin çakıştırılmasıyla tek çerçeveye taşınır: iki arşiv bir görüntü yığınını
   paylaşıyorsa TPS'nin kendi çakıştırması, yoksa BEDMAP'inki. **Her çakıştırma kullanılmadan önce size
   gösterilir.** Bir pencere iki görüntü takımını üst üste gösterir (yeşil ve eflatun, uyuştukları yerde gri);
   uyuşuyorsa *Onayla*, uyuşmuyorsa *Reddet*.
4. Bir hastanın planları çalışıp çakıştırmaları onaylanınca toplam yapılır. Sonuçlar arasında
   `<takma ad>__sessions__<profil>` olarak görünür: her tedavinin ve toplamın BED'i, her yapı, doz ve SFED
   haritaları.

![Üç fraksiyonun toplamı](images/tr/sum.png)

Çakıştırmalar Çalıştır sekmesinde bekler (*Onay bekleyen çakıştırma*). *Seans ağacı…*, *Hazır olanları topla* eksik
olanları kuyruğa alır. *Çakıştırmaları kontrol etmeden onayla* gözetimsiz çalışan bir sunucu içindir; böyle onaylanan
çakıştırmalar işaretlenir ve *Çakıştırmaları kontrol et* onları sonra gösterir.

**Her biri kendi arşivinde fraksiyonlar** (`CHARLIE-t1-f1.lgp`, `-f2`, `-f3`): her arşiv bir fraksiyondur; dozu ve
BED'i o fraksiyonundur, tedavinin tamamını seans toplamı verir. **Tek arşivde birden çok fraksiyon** (TPS'de fraksiyon
sayısı 1'den büyük): sonuç zaten tedavinin tamamıdır.

## 8. DICOM RT uyumu

![DICOM RT uyumu](images/tr/agreement.png)

BEDMAP'in dışa aktarılan RTDOSE ve RTPLAN'ı ne kadar yakından yeniden ürettiği: planı değil, BEDMAP'i denetler.
*DICOM RT uyumu* sekmesi, dağıtılan `physicsTps` profiliyle şimdiye kadar çalıştırılmış her planın TPS'nin dışa
aktardığı dosyalarla karşılaştırmasını toplar: gamma geçme oranları, %50 izodozun Dice'ı, bantlardaki doz farkı, RTPLAN'a göre odak doz
hızı ve izomerkezlerin uyumu; bütün planların özeti, bir liste ve tedavi ya da analiz tarihine göre eğilim olarak. Özetin dışında tutmak için bir planın işaretini kaldırın (fantom, deneme). *Uyum
raporunu dışa aktar* sayfayı çalışmanın kayıtları için yazar. Bu BEDMAP'in TPS'yle tutarlılık
denetimidir, bir ölçüm değildir.

## 9. Çıktı: istatistik için tek tablo

![Çıktı](images/tr/output.png)

*Çıktı* sekmesi bütün planlardan tek bir tablo yapar: SPSS, R ya da bir hesap tablosu için plan başına bir satır,
nicelik başına bir sütun.

1. Profili seçin.
2. Varsayılan sütunlar bir başlangıçtır. **Sütun eklemek** için boş bir başlık hücresine katalogdan bir ad yazın
   (`Dmean_tgt1`, `V12Gy_head`, `BEDmax_oar1` ...) ya da sağdaki listede bir niceliğe çift tıklayın. Bir sütunu taşımak
   için başlığını sürükleyin; silmek için sağ tıklayın. Kırmızı, adın katalogda olmadığı anlamına gelir.
3. *Seans toplamları* toplamların satırlarını ekler. *Katalog (Word)* her niceliği tanımı ve kaynağıyla listeler.
4. *Tabloyu kopyala* bir hesap tablosuna yapıştırır; *CSV kaydet...* ve *Excel kaydet...* bir dosya yazar.

`_gp` ile biten bir sütun aynı niceliği TPS'nin kendi dozundan alır (`gp` profili); böylece TPS'nin değeri
BEDMAP'inkinin yanında, aynı satırda durur.

## 10. Komut satırı

Pencerenin yaptığı her şey pencere olmadan da çalışır, örneğin bir sunucuda:

```
python bedmap.py inventory VERI --out CIKTI
python bedmap.py run --out CIKTI --all
python bedmap.py run --out CIKTI --plans P-001:Plan1 P-002:Plan1 --profile physicsTmr10 pksTmr10
python bedmap.py frames --out CIKTI
python bedmap.py sessions --out CIKTI
python bedmap.py agreement --out CIKTI
python bedmap.py bedrock
```

`python bedmap.py run --help` her ayarı varsayılanıyla listeler. `Programs/.venv`'in Python'unu kullanın
(Windows'ta `Programs\.venv\Scripts\python`, macOS ve Linux'ta `Programs/.venv/bin/python`).

### 10.1 Python'dan (ileri kullanım)

İki doz ızgarasının bazı karşılaştırmaları komut değil, `bedmap/compare.py`'deki Python fonksiyonlarıdır; isteyen
kullanıcı içindir. Örneğin bir çalıştırmanın motor dozu (çalıştırma klasöründeki `dose.npy`; `python tools/mapFiles.py
full CIKTI` yazar) aynı ızgaradaki başka bir dozla, örneğin pydicom ile okunan TPS RTDOSE'u ile karşılaştırılır.

```python
import numpy as np
from bedmap import compare

E = np.load('CIKTI/plans/P-001_Plan1__physicsTmr10/dose.npy')    # değerlendirilen doz (Gy)
G = ...                                                          # referans doz (Gy), aynı ızgara
spacing = (0.5, 0.5, 0.5)                                         # dizi eksenleri boyunca mm
compare.gammaIndices(E, G, spacing, [(3, 2), (2, 1)], local=True) # her (%, mm) için gamma geçme oranı, ortalama ve p95
```

- `gammaIndices`: referans maksimumunun bir eşiğinin üstünde global (`local=True` ile yerel de) gamma; tam
  (arama ızgarası yok; Ju ve ark. 2008), DICOM RT uyumundaki gamma.
- `gammaExact`: seçilen referans voksellerinde gamma karesi, her ölçüt için istenen doz normuyla.
- `distanceToAgreement`: her referans vokseli için değerlendirilen dozun referans doza eşit olduğu en yakın noktaya
  uzaklık (mm).
- `bedmap.wgpuSearch.bisection` (yalnız GPU): her referans vokseli için verilen uzaklıkta geçen en küçük doz toleransı,
  ikiye bölmeyle (ters gamma); alt düzey bir fonksiyon, argümanları açıklamasındaki gibi.

Her fonksiyonun açıklaması (`help(compare.gammaExact)`) argümanlarını verir; `compare.searchOnGpu()` tam aramaları
GPU'ya taşır.

## 11. Bir şey ters gittiğinde

| gördüğünüz | yapılacak |
|---|---|
| `venvCreator`: *No Python 3.11 or newer was found* | Python'u kurun (1.1) ve yeniden çalıştırın. |
| `venvCreator`: *The packages could not be installed* | İnternet bağlantısını denetleyin; hastane ağı engelliyor olabilir. Paketleri izin veren bir ağda elle kurun (`pip install -r requirements.txt`). |
| `venvCreator`: *WinError 10013* (yuvaya erişim izni yok) | Güvenlik programınız ya da ağ veya sistem yöneticiniz, bir betikten (`.bat`) başlatılan programların internete çıkmasına izin vermiyor olabilir. O zaman paketleri `Programs` klasöründe PowerShell'den ya da Komut İstemi'nden elle kurun: `py -3 -m venv .venv`, sonra `.venv\Scripts\python -m pip install -r BEDMAP-main\requirements.txt -r BEDROCK-main\requirements.txt`. |
| BEDMAP açılırken *Bu Python ... paketlerini içermiyor* | Başlatıcının bulduğu Python'da paketler yok: `venvCreator`'ı çalıştırın ya da başka bir Python seçin (Ayarlar, *Başlatıcıların Python'u*). |
| Linux: *no tkinter* | `sudo apt install python3-tk` (Debian, Ubuntu) ya da `sudo dnf install python3-tkinter` (Fedora). |
| macOS: *açılamıyor* | Dosyaya sağ tıklayın, *Aç*, bir kez onaylayın. |
| Pencere çift tıklayınca açılmıyor (Windows) | İletiyi görmek için `BEDMAP.bat`'ı bir Komut İstemi'nden çalıştırın. |
| *BEDROCK klasörü: bulunamadı* | Ayarlar, yanındaki *Seç...*, BEDROCK klasörünü seçin (1.5). |
| *GPU: yok, doz CPU'da hesaplanır* (Hakkında) | Kart Vulkan, Metal ya da Direct3D 12 gerektirir; sürücüsünü güncelleyin. CPU aynı modeli çalıştırır, çok daha yavaş, ve GPU'nun dozlarını verir. |
| Ayrı ekran kartı olan bir dizüstünde Hakkında (ve her planın günlüğü) tümleşik kartı (Intel, AMD Radeon Graphics) gösteriyor | BEDMAP yüksek performanslı kartı ister; Windows yine de Python'a güç tasarruflu kartı verebilir. Windows Ayarlar, *Sistem*, *Ekran*, *Grafik*: BEDMAP'in çalıştığı Python'u ekleyin (`.venv\Scripts\python.exe` ya da Ayarlar'daki *Başlatıcıların Python'u*), *Yüksek performans*ı seçin, BEDMAP'i yeniden başlatın. |
| Bir plan çalıştırılamıyor (*Kafatası: yok*) | `*Skull` yapısını RTSTRUCT'la birlikte dışa aktarın ya da kafatasını TPS'de ölçüp yeniden arşivleyin. |
| Veri klasörü başka bir bilgisayarda | BEDMAP aynı veri klasörünün burada nerede olduğunu sorar; sonuçlar ve tablolar onsuz da çalışır. |

Hakkında penceresi (sağ üstte) sürümü, GPU bulunup bulunmadığını, lisansı ve BEDMAP'e nasıl atıf yapılacağını
gösterir.
