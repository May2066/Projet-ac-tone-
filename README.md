# Propagation et interférences micro-ondes : détection de vapeurs d'acétone

Mini-projet GSR1 — Diabagate Manyeti — Encadrant : Pr. El Mamouni

Application interactive (Python / Streamlit) qui simule un interféromètre micro-ondes à deux voies avec un capteur CuO sensible à l'acétone.

## Accès en ligne (sans installation)

https://86gfw695aynzs7knsru9vv.streamlit.app/

Si l'application est en veille, cliquer sur le bouton proposé pour la réveiller (environ une minute).

Code source en ligne : https://github.com/May2066/Projet-ac-tone-

## Contenu du dossier

- `app.py` : interface de l'application (onglets A à G)
- `physique.py` : calculs physiques (propagation, interférences, capteur, dosage)
- `requirements.txt` : bibliothèques Python nécessaires
- `README.md` : ce fichier

Aucun mot de passe ni aucune clé secrète n'est utilisé.

## Installation et exécution en local

1. Installer Python 3 (https://www.python.org), en cochant « Add python.exe to PATH ».
2. Ouvrir un terminal dans le dossier du projet.
3. Installer les bibliothèques :

   ```
   pip install -r requirements.txt
   ```

4. Lancer l'application :

   ```
   streamlit run app.py
   ```

5. Le navigateur s'ouvre sur `http://localhost:8501`.

Test rapide du noyau de calcul (facultatif) : `python physique.py` doit afficher « Tous les tests passent ».

## Onglets de l'application

- **A Propagation** : onde dans un milieu avec pertes (α, β, L).
- **B Interféromètre** : voies de référence et de mesure, somme, biais de phase.
- **C Interférences** : Pₛ/P₀ en fonction de la phase, contraste, comparaison des réglages 0°, 90°, 180°.
- **D Capteur CuO** : réponse Δφ(C) et Pₛ(C)/P₀ pour 0 à 200 ppm.
- **E Dosage** : inversion d'une concentration inconnue, incertitude (bruit de phase et bruit du détecteur).
- **F Analyse** : contrôles de cohérence et hypothèses.
- **G Vue 3D** : visualisation 3D de l'onde et de l'interféromètre.

## Provenance des données

Seul point publié utilisé : variation de phase S21 d'environ 3° à 200 ppm, à 2,4 GHz, avec un bruit de phase d'environ 0,04° (Rydosz, Brudnik, Staszek, Materials 12(6), 877, 2019). Tout le reste est simulé : le mode (expérimental, paramétrique ou idéal) est affiché dans l'application.
