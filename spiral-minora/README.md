# Spiral minora — supportsiz, to'la (solid) 3D model

Rasmdagi buralgan, qo'sh spiral (DNK shaklidagi) panjarali osmono'par binoning
3D bosib chiqarish uchun moslashtirilgan modeli. **Bambu Lab A1** (256×256×256 mm) uchun.

![umumiy ko'rinish](previews/01_umumiy.png)

## Fayllar
| Fayl | Nima |
|---|---|
| `output/spiral_minora_200mm.stl` | Tayyor model (200 mm, plintus va daraxtlar bilan) |
| `output/spiral_minora_200mm.3mf` | Xuddi shu model, 3MF (Bambu Studio uchun kichikroq fayl) |
| `generate.py` | Modelni yaratuvchi kod (balandlikni o'zgartirish mumkin) |
| `previews/` | Ko'rinishlar va overhang xaritasi |

## Tekshiruv natijalari (200 mm)
- O'lcham: 150 × 125 × 200.6 mm — A1 ga sig'adi.
- Mesh **germetik (watertight)**, bitta yaxlit **to'la** jism, ichi bo'sh emas. Hajmi ≈ 532 sm³.
- Overhang (vertikaldan o'lchangan): eng ko'pi **45.5°**; 45° dan oshgan yuza jami **0.3 mm²** (amalda nol).
  70° dan oshgan (ya'ni gorizontaldan 20° dan yotiq) yuza **0 mm²** → Bambu Studio'da support
  threshold 20° qo'yilganda ham support **hosil bo'lmaydi**.
- Har bir gorizontal kesim o'qni o'z ichiga oladi → havoda boshlanadigan "orol"lar yo'q.
- Eng ingichka detallar: qovurg'a usti 2.4–3.4 mm, igna uchi Ø1.4 mm, daraxt tanasi Ø1.6 mm (0.4 nozzle uchun yetarli).

Overhang xaritasi (oq/yashil = muammosiz, sariq = 30–40°, to'q sariq = 40–45°, qizil = 45°+ — qizil yo'q):

![overhang](previews/05_overhang_xaritasi.png)

## Rasmdan farqlari (supportsiz bo'lishi uchun)
- Rasmda panjara (lattice) qovurg'alari yadrodan ajralib, havoda turadi. Bu supportsiz chiqmaydi,
  shuning uchun qovurg'alar **yadroga yopishgan bo'rtma (relyef)** qilib qilindi (chuqurligi 3.8 mm).
- Qavat plitalari pastki tomoni **~37–40° faska** bilan qilindi (tekis pastki yuza yo'q).
- Tepadagi "olov" shaklidagi uchlar pastdan o'sib, faqat yuqoriga qarab torayadi; rasmdagidek
  bir-biridan ajralgan, tashqariga egilgan uchlar yo'q.
- Pastki qismdagi kirish arkalari va odamchalar qo'shilmadi (juda kichik / support talab qiladi).
  Daraxtlar 3 qavatli archa shaklida, har qavat ostida ~39° faska bor.

## Bambu Studio sozlamalari (tavsiya)
- Supportni o'chiring (kerak emas). Model to'g'ridan-to'g'ri stolda, plintus pastda.
- Qatlam: 0.12–0.16 mm (detallar uchun), 0.2 mm ham bo'ladi.
- "To'la" bo'lishi uchun: wall loops 4–6, top/bottom shell 5+, infill 25–40% (gyroid).
  100% infill ham mumkin, lekin ≈ 660 g PLA va juda uzoq vaqt oladi.
- Baland va ingichka model: brim 5 mm va sekinroq tezlik (outer wall ~100 mm/s) tavsiya qilinadi.

## Qayta yaratish
```bash
pip install numpy trimesh manifold3d lxml networkx
python3 generate.py --height 200          # boshqa balandlik: --height 150
python3 generate.py --no-trees            # daraxtlarsiz
```
Barcha o'lchamlar balandlikka proporsional o'zgaradi. Kod oxirida germetiklik va overhang hisobotini chiqaradi.
