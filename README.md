# JCM2203 Lite 2x — VST3 (JUCE 8 CMake Project)

Полегшена фізична MNA-модель лампового преампа `JCM2203_modded_preamp` у форматі **VST3**:
- **2x Polyphase IIR** оверсемплінг за замовчуванням (плюс перемикач **`1x Eco / Direct`** та **`4x HQ`**)
- Автоматична **Dual-Mono** оптимізація (якщо `L == R`, рівняння розв’язуються лише один раз)
- 4× фізичні моделі триодів `12AX7` Нормана Корена (`V1`, `V2` та зв’язаний `V3 + V4` катодний повторювач)
- Сітковий струм (`Vgk > 0`), міжсіткові ємності Міллера, перемикачі `High 1` / `high 2`, точний FMV Tone Stack (8×8 Schur complement) та динамічна просадка живлення `400V` B+ Sag.

## Збірка на GitHub (без встановлення Visual Studio чи Xcode)
1. Створіть репозиторій на GitHub і завантажте туди **всі** файли з архіву (разом із `.github/workflows/build-vst3.yml`).
2. Відкрийте вкладку **Actions** → **Build JCM2203 Lite 2x VST3** (запуститься автоматично після `push` у `main`/`master` або через **Run workflow**).
3. У розділі **Artifacts** завантажте готовий плагін:
   - **Windows**: `JCM2203Lite2x-Windows-VST3` → скопіюйте `JCM2203 Lite 2x.vst3` у `C:\Program Files\Common Files\VST3`
   - **macOS (Universal arm64 + x86_64)**: `JCM2203Lite2x-macOS-VST3` → скопіюйте у `~/Library/Audio/Plug-Ins/VST3`
   - **Linux**: `JCM2203Lite2x-Linux-VST3` → скопіюйте у `~/.vst3`

## Локальна збірка (CMake 3.22+ та C++17)
```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --target JCM2203Lite2x_VST3 --parallel 4
```
Готовий `.vst3` з’явиться у `build/JCM2203Lite2x_artefacts/Release/VST3/` (або `build/JCM2203Lite2x_artefacts/VST3/`).

### Залежності для Linux (Ubuntu / Debian)
```bash
sudo apt-get update && sudo apt-get install -y \
  build-essential ninja-build pkg-config libasound2-dev libjack-jackd2-dev \
  libcurl4-openssl-dev libfontconfig1-dev libfreetype-dev libx11-dev \
  libxcomposite-dev libxcursor-dev libxext-dev libxinerama-dev \
  libxrandr-dev libxrender-dev libxi-dev libgl1-mesa-dev libglu1-mesa-dev mesa-common-dev
```
