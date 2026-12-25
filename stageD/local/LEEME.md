# Correr la búsqueda exacta de cinco arcos en una PC

Este paquete corre el Cómputo K6 de la octava parte para **k = 5 arcos** en una máquina propia, repartido en trabajos que se pueden pausar y retomar. Ver `stageD/ANGULAR.md` y `stageD/README.md` (octava y novena parte).

**Cuánto tarda (estimación, no medición).** Cinco arcos son unas 5·10¹² cajas, con una incertidumbre de un factor 3 para cada lado. La estimación sale de que el costo creció unas 500 veces de tres a cuatro arcos, y de tajadas de cinco arcos ya corridas.
- Un núcleo hace alrededor de 10⁶ cajas por segundo. Con los 12 hilos de un Ryzen 5 3600X, contá unas 8·10⁶.
- Eso da **alrededor de una semana** de PC prendida, entre 3 días y 3 semanas.
- `status` muestra la velocidad real desde el primer día. Las tajadas de a₁ chico son las más caras, así que el avance no es parejo.

**Qué no sirve.** La GPU (GTX 1650) no ayuda: la búsqueda es un árbol irregular en doble precisión. OpenMP tampoco hace falta, porque el repartidor ya corre un proceso por hilo.

## 1. Instalar Linux dentro de Windows (WSL), una sola vez

En PowerShell **como administrador**:
```powershell
wsl --install
```
Reiniciá la PC. Al volver se abre Ubuntu y te pide un usuario y una contraseña (son solo de Ubuntu). Después, en esa ventana de Ubuntu:
```bash
sudo apt update && sudo apt install -y build-essential python3 git
```

## 2. Bajar el código y compilar

El repositorio es público, así que `git clone` no pide usuario. También podés bajar el ZIP de la rama desde GitHub (Code → Download ZIP).
```bash
git clone --branch claude/ecstatic-ramanujan-ber0pp https://github.com/DanoTom/erdosexploration2.git
```
```bash
cd erdosexploration2/stageD/local && gcc -O3 -march=native -o kpair ../src/kpair.c -lm
```

## 3. Autotest (un minuto, obligatorio)

```bash
python3 kpair_runner.py selftest
```
Tiene que terminar con `selftest: everything matches`. Compara el número exacto de cajas con mis corridas de referencia y prueba que cortar y continuar no pierde trabajo.
- Si algo no coincide, no corras nada y mandame la salida.
- Como última opción, recompilá con `-O2 -ffp-contract=off` en lugar de `-O3 -march=native` y volvé a probar.

## 4. Correr

Antes, en Windows: Configuración → Sistema → Energía, poné "Suspender" en **Nunca** mientras esté enchufada. Dejá la ventana de Ubuntu abierta, porque cerrarla corta la corrida.
```bash
python3 kpair_runner.py run --k 5 --jobs 11 --log k5.log
```
- `--jobs 11` deja un hilo libre para que la PC se pueda usar. Con `--jobs 12` va un poco más rápido.
- **Pausar:** Ctrl+C. **Retomar:** el mismo comando. Nada se pierde salvo los trabajos que estaban corriendo, que vuelven a empezar (cada uno dura como mucho 30 minutos).
- Cada trabajo que pasa los 30 minutos (`--budget`) devuelve las cajas que le faltan, y esas pasan a ser trabajos nuevos. No se repite trabajo.
- Si aparece una línea con `!!`, avisame. Puede ser una caja sin resolver (un posible contraejemplo o un problema de precisión) o un trabajo que falló.

Para ver el avance, en otra ventana de Ubuntu:
```bash
cd erdosexploration2/stageD/local && python3 kpair_runner.py status --log k5.log
```

**Repartir entre máquinas.** `--range 0 960` y `--range 960 1920` corren cada mitad de las tajadas de a₁, cada una con su propio `--log`.

## 5. Al terminar

```bash
python3 kpair_runner.py verify --log k5.log
```
Tiene que decir `COMPLETE: every box of the k = 5 search is closed (all 1920 slices)`.

**Qué me traés:** el archivo `k5.log` (texto). Adjuntalo en el chat, o subilo a la rama en `stageD/results/` desde GitHub (Add file → Upload files).
- Con eso corro `verify` de mi lado y vuelvo a correr acá una muestra al azar de trabajos, para comparar el número exacto de cajas.
- Si coincide, el resultado pasa a la documentación como [CERTIFICADO], con el registro como certificado.
- El registro no guarda tu nombre ni el de la máquina: solo los trabajos, sus tiempos y un hash del programa compilado.

## Sin WSL (Windows nativo)

También anda con GCC para Windows (por ejemplo WinLibs, descomprimido y agregado al PATH) y Python de python.org:
```powershell
gcc -O3 -march=native -o kpair.exe ..\src\kpair.c
```
```powershell
py kpair_runner.py selftest
```
Los demás comandos son iguales, cambiando `python3` por `py`. WSL es el camino más probado: es el mismo entorno donde se generaron los valores de referencia.
