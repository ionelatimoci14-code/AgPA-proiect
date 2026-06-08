# Simulare gravitationala N-Body cu MPI

Pentru explicatia pe inteles si pasii de baza, incepe cu `GHID_SIMPLU.md`.

Proiectul implementeaza o simulare gravitationala N-Body in C. Exista doua variante:

- `nbody_seq.c` - implementare secventiala pentru validare.
- `main.c` - implementare paralela MPI, bazata pe `MPI_Allgatherv`.

Logica fizica este comuna in `nbody_common.c` si `nbody_common.h`.

## Fisiere

- `nbody_common.h` - structura `Body` si prototipurile functiilor.
- `nbody_common.c` - initializare, calcul forte, integrator Leapfrog si energie.
- `nbody_seq.c` - program secvential.
- `main.c` - program MPI.

## Compilare

Varianta secventiala:

```bash
gcc nbody_seq.c nbody_common.c -o nbody_seq -lm
```

Varianta MPI:

```bash
mpicc main.c nbody_common.c -o nbody_mpi -lm
```

Pe Windows, executabilele pot deveni `nbody_seq.exe` si `nbody_mpi.exe`.

Daca folosesti MSYS2 pe Windows, deschide un terminal nou dupa instalare si ruleaza aceleasi comenzi din folderul proiectului.

## Rulare simpla

Varianta secventiala:

```bash
./nbody_seq 1000 100 0.01
```

Varianta MPI:

```bash
mpiexec -n 4 ./nbody_mpi 1000 100 0.01
```

Pe Windows:

```bash
mpiexec -n 4 nbody_mpi.exe 1000 100 0.01
```

Daca PowerShell nu recunoaste comanda `mpiexec`, ruleaza in acelasi terminal:

```powershell
$env:Path = "C:\Program Files\Microsoft MPI\Bin;C:\msys64\ucrt64\bin;" + $env:Path
```

apoi:

```powershell
mpiexec -n 4 .\nbody_mpi.exe 1000 100 0.01
```

Argumentele sunt:

- `1000` - numarul de corpuri
- `100` - numarul de pasi de simulare
- `0.01` - pasul de timp `dt`

## Validare

Pentru validare, ruleaza:

```bash
mpiexec -n 1 nbody_mpi.exe 100 100 0.01
mpiexec -n 2 nbody_mpi.exe 100 100 0.01
mpiexec -n 4 nbody_mpi.exe 100 100 0.01
```

Testele rulate pe acest sistem au produs:

| Procese | Timp (s) | Drift relativ |
|---:|---:|---:|
| 1 | 0.039026 | -6.2331257196e-16 |
| 2 | 0.016080 | 4.1554171464e-16 |
| 4 | 0.009488 | 2.0777085732e-16 |

Drift-ul foarte mic arata ca energia este stabila pentru testul ales.

## Ce masoara programul

La final sunt afisate:

- timpul de executie;
- energia initiala;
- energia finala;
- drift-ul relativ al energiei;
- primele pozitii si viteze finale.

Drift-ul energiei este util pentru a verifica stabilitatea numerica a integratorului Leapfrog.
