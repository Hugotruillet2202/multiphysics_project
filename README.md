# Multiphysics project

Solveur de fluides 2D sur grille MAC (projet MATH0471) :
semi-lagrangien, puis PIC, FLIP et APIC.

## Contexte

Ce dépôt est mon implémentation personnelle du projet du cours de **MATH0471** (Université de Liège), consacré aux méthodes Particle-in-Cell en mécanique des fluides. Je suis l'énoncé de l'édition 2026.

Je réalise ce projet en autodidacte, dans le cadre de mon étude de la physique. Je ne suis pas inscrit au cours : il s'agit d'un projet d'apprentissage, pas d'un rendu officiel.

## État d'avancement
- [x] Grille MAC (indexation de p, u, v)
- [x] Divergence discrète
- [x] Solveur de pression (Jacobi amorti) avec parois solides
- [x] Projection : vitesse à divergence nulle
- [x] Paramètres lus depuis un fichier JSON
- [x] Sorties VTK (p, u, v, divergence) pour ParaView
- [x] Advection Semi-lagrangien (puis OpenMP)
- [x] Diffusion visqueuse 
- [ ] PIC / FLIP / APIC
- [ ] Cas tests (Couette, cylindre, rupture de barrage)

## Dépendance 
- g++ avec le support de C++17
- [nlohmann/json](https://github.com/nlohmann/json) (Fedora : `sudo dnf install json-devel`)
- ParaView, pour visualiser les résultats

## Compilation
```bash
mkdir -p build 
g++ -std=c++17 -O2 -Wall -Wextra src/main.cpp -o build/solver
```

## Utilisation
Depuis la racine du dépôt :
```bash
./build/solver               # lit input/case.json     
./build/solver autre.json    # lit un autre fichier de paramètres
```

Les paramètres (domaine, grille, pas de temps, solveur) sont décrits dans 
`input/case.json`. Les champs sont écrits dans `output/` au format VTK
(`p_0000.vtk`, `u_0000.vtk`, `v_OOOO.vtk`, `div_0000.vtk`, ...) : ouvrir
dans Paraview avec *File -> Open*, puis *Apply*.