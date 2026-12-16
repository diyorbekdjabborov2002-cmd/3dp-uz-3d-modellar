# Barg shaklidagi osvejitel ushlagichi (mashina stakan joyi uchun)

Mashinaning stakan joyiga qo'yiladigan, shar shaklidagi osvejitelni ikki barg orasida
ushlab turadigan adapter. **Bambu Lab A1** uchun, **supportsiz** bosib chiqarishga moslangan.

![shar bilan](previews/01_shar_bilan.png)

## O'lchamlar (standart)
| | |
|---|---|
| Umumiy | **105 × 82 × 110 mm** (eni × qalinligi × balandligi) |
| Stakan qismi | Ø70 mm tepada, Ø66 mm pastda, balandligi 40 mm, 16 ta vertikal ariqcha |
| Halqa (yoqa) | Ø82 mm, ostida 45° faska |
| Shar uchun o'rindiq | **Ø88 mm shar** uchun (0.8 mm bo'shliq bilan), shar 7 mm cho'kib turadi |
| Barglar | ikkita, sharni ekvatoridan ~22 mm yuqorigacha quchoqlaydi, uchlari tashqariga sal egilgan, tomirlari bo'rtma |

## Fayllar
| Fayl | Nima |
|---|---|
| `output/barg_osvejitel_ushlagich_shar88_stakan70.stl` | Tayyor model |
| `output/barg_osvejitel_ushlagich_shar88_stakan70.3mf` | Xuddi shu, 3MF (Bambu Studio uchun) |
| `generate.py` | Parametrik kod (shar va stakan diametrini o'zgartirish mumkin) |
| `previews/` | Ko'rinishlar va overhang xaritasi |

## Tekshiruv natijalari
- Mesh **germetik (watertight)**, bitta yaxlit jism, hajmi ≈ 222 sm³ (slayserda infill bilan yengil chiqadi).
- Overhang (vertikaldan): eng ko'pi **53.8°**; 50° dan oshgan yuza bor-yo'g'i **38 mm²**.
  70° dan oshgan (gorizontaldan 20° dan yotiq) yuza **0 mm²** → support threshold 20° bo'lsa ham
  support **hosil bo'lmaydi**.
- Barglar halqa ustidagi 45° "oyoq"dan o'sib chiqadi, sharning pastki yotiq qismi havoda bosilmaydi.
  Ekvatordan yuqorida barglar faqat tashqariga egiladi, shuning uchun ichki tomoni pastga qaramaydi.

![overhang](previews/05_overhang_xaritasi.png)

(oq/yashil = muammosiz, sariq = 40–50°, to'q sariq = 50–70°, qizil = 70°+ — qizil yo'q)

## Rasmdan farqlari
- Stakan qismi ichi bo'sh emas (to'la, slayserda infill bilan) — shunda shar o'rindig'i ostida
  havoda osilgan "ship" bo'lmaydi va supportsiz chiqadi.
- Pastki yuzadagi radial chiziqlar qo'shilmadi (stolga tegadigan yuzada ular ko'prik bo'lib qoladi).

## Bambu Studio sozlamalari (tavsiya)
- Material: **PETG** (yoki ABS/ASA). PLA yozda issiq mashinada yumshab qolishi mumkin.
- Support o'chiq, model stakan tagi bilan stolda (fayldagi holatda).
- Qatlam 0.16–0.2 mm, wall loops 3–4, infill 15–20% (gyroid), brim shart emas.

## Boshqa o'lcham uchun qayta yaratish
```bash
pip install numpy trimesh manifold3d lxml networkx
python3 generate.py --ball 88 --cup 70      # shar diametri va stakan diametri (mm)
python3 generate.py --ball 80 --cup 74
```
Boshqa parametrlar (`top_z`, barg eni, qalinligi, egilishi) `default_params()` ichida.
Ko'rinish rasmlari: `tools/render.html` + `tools/shoot.js` (three.js + Playwright).
