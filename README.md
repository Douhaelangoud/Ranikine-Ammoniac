# Cycle de Rankine à l'ammoniac (OTEC) : DWSIM et Python

Simulation d'un cycle de Rankine à l'ammoniac qui utilise la différence de température entre l'eau de surface et l'eau profonde pour produire du travail. Le cycle est modélisé dans **DWSIM**, puis recalculé en **Python**, et les résultats sont comparés.

Simulation de référence : projet FOSSEE DWSIM Flowsheeting n°1084 (B. D. Chatumba et E. Mtatiro, Marwadi University).

## Contenu du dépôt

| Fichier | Description |
|---|---|
| `AMMONIUM AND WATER.dwxmz` | Simulation DWSIM reproduite |
| `rankine-ammoniac.py` | Modèle Python du même cycle |

## Description du procédé

- **Flux 1** : ammoniac en vapeur saturée à 20 °C, 1 kg/s.
- **Turbine (X-1)** : détente jusqu'à la pression de saturation à 10 °C, rendement adiabatique de 75 %.
- **Condenseur (HX-3)** : l'ammoniac est condensé en liquide saturé par l'eau profonde (5 °C).
- **Pompe (PUMP-1)** : remonte la pression à celle du flux 1, rendement de 75 %.
- **Évaporateur (HX-2)** : l'ammoniac redevient vapeur saturée à 20 °C grâce à l'eau de surface (25 °C).
- **Recycle (R-1)** : ferme la boucle (flux 1A vers flux 1).

Le flux « eau profonde » est un mélange **50 % mol. NH₃ / 50 % mol. H₂O**, comme dans le fichier d'origine. L'eau de surface est de l'eau pure.

## Données d'entrée

| Flux | Température | Pression | Débit | Composition |
|---|---|---|---|---|
| Ammoniac (flux 1) | 20 °C, VF = 1 | calculée | 1 kg/s | NH₃ = 1 |
| Eau profonde | 5 °C | 1 atm | 35,3564 kg/s | NH₃ 0,5 / H₂O 0,5 (molaire) |
| Eau de surface | 25 °C | 1 atm | 180,7715 kg/s | H₂O = 1 |

**Modèle thermodynamique** : Peng-Robinson (DWSIM et Python).

## Utilisation

### DWSIM
Ouvrir `AMMONIUM AND WATER.dwxmz` avec DWSIM puis lancer le calcul (F5).

### Python
```
pip install thermo scipy
python rankine-ammoniac.py
```

## Résultats : comparaison DWSIM / Python

| Grandeur | DWSIM | Python | Écart |
|---|---|---|---|
| P1 (atm) | 8,43441 | 8,42940 | 0,06 % |
| T2 (°C) | 9,99996 | 10,00000 | 0,00 % |
| Fraction vapeur du flux 2 | 0,9847 | 0,9845 | 0,02 % |
| T4 (°C) | 10,077 | 10,089 | 0,12 % |
| Travail turbine (kW) | 32,21 | 32,38 | 0,5 % |
| Travail pompe (kW) | 0,5168 | 0,5763 | 11,5 % |
| Q condenseur (kW) | 1243,8 | 1244,5 | 0,06 % |
| Q évaporateur (kW) | 1275,5 | 1276,3 | 0,06 % |
| T eau de surface en sortie (°C) | 23,434 | 23,433 | 0,005 % |
| T eau profonde en sortie (°C) | 7,043 | 6,876 | 2,4 % |
| Fraction vapeur eau profonde en sortie | 0,1901 | 0,2132 | 12 % |

Rendement thermique net calculé : environ **2,5 %**.

## Remarques sur les écarts

- **Paramètre d'interaction NH₃–H₂O (kij)** : DWSIM ne l'affiche pas, et le mélange de l'eau profonde y est très sensible. Dans le script Python, kij (≈ −0,236) est calibré pour retrouver la fraction vapeur d'entrée de DWSIM (0,1724). C'est un paramètre d'ajustement. Les valeurs de sortie de l'eau profonde ne sont pas ajustées.
- **Travail de la pompe** : Peng-Robinson sans correction de volume surestime le volume molaire du liquide, ce qui augmente le travail de pompe. DWSIM semble utiliser une densité liquide plus proche de la réalité.
- **Pressions** : de petits écarts viennent des constantes de l'ammoniac (Tc, Pc, ω) qui diffèrent légèrement d'une base de données à l'autre.

## Référence

Borgnakke, C. et Sonntag, R. E., *Fundamentals of Thermodynamics*, 7e éd., John Wiley & Sons.

## Auteur

Douha El Angoud
