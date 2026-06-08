# Implementarea si optimizarea unei simulari gravitationale N-Body folosind MPI

## Date proiect

**Tema:** Implementarea si optimizarea unei simulari gravitationale N-Body folosind MPI  
**Limbaj:** C  
**Tehnologii:** MPI, MSYS2, GCC, Microsoft MPI Runtime  
**Scop:** realizarea unei variante secventiale si a unei variante paralele MPI pentru simularea interactiunilor gravitationale dintre mai multe corpuri.

## Cuprins

1. Descrierea problemei
2. Descrierea algoritmica
3. Structura proiectului
4. Modelul de date
5. Integrarea miscarii prin Leapfrog
6. Paralelizarea cu MPI
7. Compilare si rulare
8. Testare si rezultate
9. Explicatie scurta pentru prezentare
10. Concluzii
11. Bibliografie

## 1. Descrierea problemei

Problema N-Body descrie evolutia unui sistem format din `N` corpuri care interactioneaza gravitational. Fiecare corp are o masa, o pozitie, o viteza si o forta rezultanta. In fiecare pas al simularii se calculeaza forta totala exercitata asupra fiecarui corp de toate celelalte corpuri, apoi se actualizeaza viteza si pozitia.

Aceasta problema apare in astrofizica, mecanica cereasca si simulari cosmologice. Ea poate fi folosita pentru a modela miscarea planetelor, interactiunea stelelor dintr-un roi stelar sau dinamica galaxiilor.

Modelul fizic folosit este legea atractiei universale a lui Newton:

```text
F = G * m1 * m2 / r^2
```

unde `G` este constanta gravitationala, `m1` si `m2` sunt masele corpurilor, iar `r` este distanta dintre ele. In implementare se foloseste si un termen mic de regularizare, numit `epsilon`, pentru a evita impartirea la zero sau valori foarte mari ale fortei atunci cand doua corpuri sunt foarte apropiate.

## 2. Descrierea algoritmica

Algoritmul implementat este metoda directa. Pentru fiecare corp `i`, se parcurg toate celelalte corpuri `j`, iar contributia fortei gravitationale este adaugata la forta totala a corpului `i`.

Pentru un singur pas al simularii, complexitatea este:

```text
O(N^2)
```

Pentru `T` pasi, complexitatea totala devine:

```text
O(T * N^2)
```

Aceasta complexitate creste rapid cand numarul de corpuri devine mare. Din acest motiv, problema este potrivita pentru paralelizare. Calculul fortei pentru corpuri diferite poate fi impartit intre mai multe procese MPI.

## 3. Structura proiectului

Proiectul contine urmatoarele fisiere:

| Fisier | Rol |
|---|---|
| `nbody_common.h` | defineste structura `Body` si prototipurile functiilor |
| `nbody_common.c` | contine functiile comune pentru calculul fortelor, Leapfrog si energie |
| `nbody_seq.c` | implementarea secventiala |
| `main.c` | implementarea paralela MPI |
| `README.md` | instructiuni de compilare si rulare |
| `GHID_SIMPLU.md` | explicatie pe scurt, pentru intelegerea proiectului |

Separarea codului in fisiere comune ajuta la pastrarea clara a logicii. Functiile fizice sunt folosite atat de varianta secventiala, cat si de varianta MPI.

## 4. Modelul de date

Fiecare corp este reprezentat prin structura `Body`:

```c
typedef struct {
    double mass;
    double x, y, z;
    double vx, vy, vz;
    double fx, fy, fz;
} Body;
```

Campurile au urmatoarea semnificatie:

- `mass` - masa corpului;
- `x, y, z` - pozitia in spatiu;
- `vx, vy, vz` - viteza pe cele trei axe;
- `fx, fy, fz` - forta rezultanta pe cele trei axe.

Initializarea este determinista, nu aleatoare. Astfel, pentru aceiasi parametri de intrare, programul produce rezultate comparabile intre rulari.

## 5. Integrarea miscarii prin Leapfrog

Pentru actualizarea pozitiei si vitezei se foloseste metoda Leapfrog. Aceasta metoda este mai stabila numeric decat metoda Euler simpla si este potrivita pentru simulari fizice in care se doreste conservarea energiei pe termen mai lung.

Un pas Leapfrog este:

1. se actualizeaza viteza pe jumatate de pas;
2. se actualizeaza pozitia pe un pas intreg;
3. se recalculeaza fortele;
4. se actualizeaza viteza pe inca jumatate de pas.

Prin aceasta schema, viteza si pozitia sunt actualizate alternant, de unde provine si numele metodei.

## 6. Paralelizarea cu MPI

In varianta MPI, corpurile sunt impartite intre procese. Daca `N` nu se imparte exact la numarul de procese `P`, primele procese primesc cate un corp in plus. Astfel, impartirea ramane cat mai echilibrata.

Fiecare proces:

1. primeste o zona locala de corpuri;
2. calculeaza fortele doar pentru corpurile locale;
3. actualizeaza vitezele si pozitiile locale;
4. sincronizeaza datele cu celelalte procese folosind `MPI_Allgatherv`.

Toate procesele pastreaza o copie completa a vectorului de corpuri, deoarece pentru calculul fortei asupra unui corp este nevoie de pozitiile si masele tuturor celorlalte corpuri.

Functia `MPI_Allgatherv` este potrivita deoarece permite colectarea unor bucati de dimensiuni diferite de la fiecare proces. Acest lucru este important cand numarul de corpuri nu se imparte exact la numarul de procese.

## 7. Compilare si rulare

Pe sistemul folosit pentru testare au fost instalate:

- MSYS2;
- `gcc`;
- `mpicc`;
- Microsoft MPI Runtime, pentru comanda `mpiexec`.

Compilarea variantei secventiale:

```bash
gcc nbody_seq.c nbody_common.c -o nbody_seq -lm
```

Compilarea variantei MPI:

```bash
mpicc main.c nbody_common.c -o nbody_mpi -lm
```

Rulare MPI pe Windows:

```powershell
mpiexec -n 4 .\nbody_mpi.exe 100 100 0.01
```

Parametrii sunt:

- `100` - numarul de corpuri;
- `100` - numarul de pasi ai simularii;
- `0.01` - pasul de timp `dt`.

Daca PowerShell nu recunoaste comanda `mpiexec`, se poate actualiza temporar variabila `Path`:

```powershell
$env:Path = "C:\Program Files\Microsoft MPI\Bin;C:\msys64\ucrt64\bin;" + $env:Path
```

## 8. Testare si rezultate

Au fost rulate teste cu:

```text
N = 100
T = 100
dt = 0.01
```

Rezultatele obtinute sunt:

| Procese MPI | Timp executie (s) | Energie initiala | Energie finala | Drift relativ |
|---:|---:|---:|---:|---:|
| 1 | 0.039026 | -1.6537323285e+26 | -1.6537323285e+26 | -6.2331257196e-16 |
| 2 | 0.016080 | -1.6537323285e+26 | -1.6537323285e+26 | 4.1554171464e-16 |
| 4 | 0.009488 | -1.6537323285e+26 | -1.6537323285e+26 | 2.0777085732e-16 |

Drift-ul relativ este foarte mic, ceea ce arata ca energia se conserva bine pentru testul ales. Timpul de executie scade cand numarul de procese creste, ceea ce indica faptul ca paralelizarea are efect pozitiv.

## 9. Explicatie scurta pentru prezentare

Pentru prezentare, proiectul poate fi explicat astfel:

```text
Am implementat problema N-Body, care calculeaza interactiunile gravitationale dintre mai multe corpuri. Fiecare corp interactioneaza cu toate celelalte corpuri, deci algoritmul direct are complexitatea O(N^2).

Mai intai am realizat o varianta secventiala, apoi o varianta paralela cu MPI. In varianta MPI, corpurile sunt impartite intre procese. Fiecare proces calculeaza fortele pentru corpurile lui, iar dupa fiecare pas datele sunt sincronizate prin MPI_Allgatherv.

Pentru actualizarea miscarii am folosit metoda Leapfrog, deoarece este mai stabila numeric decat Euler simplu. La final am masurat timpul de executie si drift-ul relativ al energiei. Drift-ul foarte mic arata ca energia se conserva bine in simularea realizata.
```

Ideile principale care trebuie retinute sunt:

- problema N-Body calculeaza interactiuni gravitationale;
- complexitatea algoritmului direct este `O(N^2)`;
- MPI imparte corpurile intre procese;
- `MPI_Allgatherv` sincronizeaza rezultatele intre procese;
- Leapfrog ajuta la stabilitate numerica;
- drift-ul mic arata ca energia se conserva bine.

## 10. Concluzii

In acest proiect a fost implementata o simulare gravitationala N-Body folosind metoda directa `O(N^2)`. Implementarea include o varianta secventiala si o varianta paralela MPI.

Varianta MPI distribuie corpurile intre procese, calculeaza fortele local si sincronizeaza datele prin `MPI_Allgatherv`. Rezultatele experimentale arata ca programul ruleaza corect, energia ramane stabila, iar timpul de executie scade atunci cand se folosesc mai multe procese.

Pentru dezvoltari viitoare se pot adauga optimizari mai avansate, cum ar fi algoritmul ring-pass, tratarea fuziunilor intre corpuri sau benchmark-uri pe un numar mai mare de procese.

## 11. Bibliografie

1. Hockney, R. W., & Eastwood, J. W. - *Computer Simulation Using Particles*, Taylor & Francis, 1988.
2. Binney, J., & Tremaine, S. - *Galactic Dynamics*, Princeton University Press, 2008.
3. Barnes, J., & Hut, P. - *A hierarchical O(N log N) force-calculation algorithm*, Nature, 1986.
4. Message Passing Interface Forum - *MPI: A Message-Passing Interface Standard*, Version 4.0.
5. Microsoft MPI Documentation.
