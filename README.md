# VEP-rust-local

Kit portable Windows x64 pour annoter des exomes constitutionnels en solo, duo ou trio. Le moteur Rust est **vep-rs 1.1.0**, avec un cache Ensembl 116 GRCh38. Le programme conserve les annotations par allèle et transcrit, les observations familiales et les fichiers d’entrée pour Tandem_running. Aucune classe ACMG n’est calculée.

## Démarrer

**[Télécharger le kit Windows x64 prêt à l’emploi](https://github.com/martbro/VEP-rust-local/releases/latest/download/VEP-rust-local-Windows-x64.zip)** pour Windows 10 ou 11. Le kit inclut Python et les deux exécutables Rust. La préparation des ressources utilise curl.exe.

1. Utiliser **Extraire tout** dans l’Explorateur Windows et choisir un nouveau dossier.
2. Ouvrir PowerShell dans le dossier qui contient ensemble `vep-local.cmd`, `python`, `bin`, `demo` et `examples`.
3. Lancer `.\vep-local.cmd --help` pour afficher les commandes disponibles.

Si Windows affiche « Le chemin d’accès spécifié est introuvable » dans `VEP-rust-local-main`, la commande **Code → Download ZIP** de GitHub fournit les sources seules. Utiliser le lien du kit ci-dessus. Dans le dossier du kit extrait, `Test-Path .\python\python.exe` doit renvoyer `True`.

Pour vérifier l’installation hors ligne, lancer le test suivant avec la référence réduite et les scores SpliceAI de démonstration du projet amont.

```powershell
.\vep-local.cmd annotate --data demo --vcf examples\trio.vcf --family examples\famille.tsv --out essai-trio
```

Le résultat attendu comporte quatre allèles annotés, dont deux candidats de novo (ALT G aux positions 21:17619500 et 21:17619700) et un petit indel dont un génotype parental manque. Le dossier de sortie doit être nouveau. Les données de démonstration servent exclusivement à cet essai.

## Installer les ressources une fois

Utiliser le SSD externe, par exemple E:. Prévoir plusieurs centaines de Go libres. Les VCF et index gnomAD **exomes** représentent à eux seuls environ **198 Go**. Le FASTA, le cache, les pistes et les fichiers de travail s’y ajoutent. La lecture par chromosome, deux threads VEP, le FASTA indexé et les fichiers temporaires sur disque limitent la RAM. La consommation maximale sur un exome complet et le temps de préparation dépendent du SSD et des ressources choisies.

```powershell
.\vep-local.cmd setup --data E:\VEP\GRCh38-116
.\vep-local.cmd verify --data E:\VEP\GRCh38-116
```

L’installation télécharge depuis Ensembl, ClinGen, ClinVar, gnomAD, UCSC et les fournisseurs de prédictions. Elle écrit les URL et empreintes des téléchargements puis un inventaire SHA-256. Avant de déclarer le profil prêt, elle annote un SNV gnomAD de contrôle sur chacun des 24 chromosomes avec les sources réellement configurées. Relancer la même commande après une coupure. Garder la même sélection et un seul installateur actif par répertoire. Pour mettre à jour les ressources, installer un nouvel instantané dans un autre dossier.

Les options **du setup** comprennent `--genomes` pour gnomAD génomes (+563 Go environ), `--cadd` pour CADD v1.7 et `--extra chemin.json` pour les pistes complémentaires du laboratoire. Pour les sources à accès ou licence spécifiques, placer les fichiers GRCh38 et leurs index dans le sous-dossier `licensed` du répertoire des ressources. L’exemple pour dbNSFP et les prédictions SpliceAI SNV/indels remplace la configuration MANE SNV par les deux tables indiquées. Adapter les noms, colonnes et versions aux fichiers détenus avant de lancer setup. [Exemple de configuration](examples/complements.json) · [Formats et licences documentés par vep-rs](https://github.com/natera-open-source/vep-rs/blob/v1.1.0/docs/plugins.md)

## Annoter hors ligne

```powershell
.\vep-local.cmd annotate --vcf E:\exomes\famille.vcf.gz --family E:\exomes\famille.tsv --data E:\VEP\GRCh38-116 --out E:\resultats\famille01
```

Le VCF conjoint doit contenir les identifiants des échantillons et les génotypes. Le tableau familial est facultatif en solo. En session interactive, le programme demande son chemin pour un duo ou trio. Renseigner un cas index, puis les parents présents. Les noms doivent correspondre exactement à l’en-tête du VCF. Les colonnes sont séparées par une tabulation. [Modèle de fichier familial](examples/famille.tsv)

| Colonne | Valeurs |
| --- | --- |
| sample | Identifiant VCF |
| role | proband, mother, father |
| affected | yes, no, unknown |
| karyotype | XX, XY ou unknown, facultatif pour le cas index |
| parentage | assumed ou confirmed, facultatif pour chaque parent |

Les chromosomes 1 à 22, X et Y sont acceptés avec ou sans préfixe chr. Le programme vérifie REF contre le FASTA. Il traite les SNV et indels de moins de 50 bases modifiées, et exclut mitochondrie, contigs alternatifs et ALT symboliques. Sur une ligne mixte, les colonnes d’origine sont conservées pour préserver les génotypes et les index ALT. Un ALT hors périmètre reste sans CSQ, avec FAM_ORIGIN manquant.

### Observations familiales

Le candidat de novo autosomique exige un allèle hétérozygote chez le cas index, deux génotypes parentaux diploïdes fiables dépourvus de cet ALT et zéro lecture de l’ALT chez chaque parent. Les contrôles techniques du kit sont FILTER=PASS, FT passant ou non renseigné, DP ≥ 10, GQ ≥ 20, somme des AD ≥ 10, et pour un hétérozygote au moins 3 lectures ALT avec une fraction entre 20 et 80 %. Ces seuils sont des choix de dépistage technique. Les génotypes originaux et les motifs de qualité sont exportés. Pour X/Y, le modèle utilise le caryotype déclaré du cas index, la ploïdie des appels et les régions pseudo-autosomiques GRCh38. Hors de ces régions, un cas XY peut avoir un candidat sur X après examen de la mère, ou sur Y après examen du père. Dans ces situations le champ Tandem qui demande les deux parents testés reste faux. Les cas sans modèle exploitable sont signalés pour revue. Un duo peut établir que l’allèle est observé chez le parent testé. Un parent non testé ou non appelable ne permet pas de retenir un candidat de novo.

Le contexte Tandem distingue la filiation déclarée et le candidat dérivé des lectures. Le candidat reste à valider (`denovo_established: false`). Le statut atteint ne suffit pas à renseigner la concordance avec une maladie. La relecture peut ensuite compléter le contexte de l’allèle dans Tandem.

### Sorties

| Fichier | Contenu |
| --- | --- |
| annote.vcf | VCF avec échantillons, conséquences CSQ, ALLELE_NUM et observation familiale FAM_ORIGIN par ALT |
| annotations.jsonl | Annotations par allèle et conséquence, champs VEP, références ClinGen et observations publiées disponibles |
| famille.jsonl | Génotypes, profondeurs alléliques, qualité, statut symptomatique et origine proposée par allèle |
| tandem.vcf | SNV portés par le cas index pour la classification ultérieure |
| tandem.annotations.jsonl | Lignes d’annotation importables dans l’index Tandem |
| tandem.contextes.json | Zygosité exploitable et observations de novo à relire par allèle |
| analyse.json, vep.log | Versions, provenance, compteurs, messages du moteur |

Depuis le dossier de Tandem, indexer puis utiliser les exports. Remplacer python par le chemin de son interpréteur portable si nécessaire.

```powershell
python -m acmg_snv index E:\resultats\famille01\tandem.annotations.jsonl E:\resultats\famille01\tandem.sqlite
python -m acmg_snv vcf E:\resultats\famille01\tandem.vcf --annotation-db E:\resultats\famille01\tandem.sqlite --contexts E:\resultats\famille01\tandem.contextes.json -o E:\resultats\famille01\interprete.vcf
```

Les indels restent dans les sorties complètes. La version de Tandem testée documente la classification des substitutions des régions codantes et d’épissage. [Manuel Tandem](https://github.com/martbro/Tandem_running/blob/main/docs/manuel-annotation-contexte.md)

## Couverture des annotations

Le profil de base prépare conséquences, HGVS, MANE, domaines, REVEL, AlphaMissense, SpliceAI MANE pour les SNV, MaxEntScan, LoFTEE, NMD, Downstream, NearestExonJB, LOEUF, LoFtool, BLOSUM62, Grantham, phyloP, phastCons, couverture et fréquences gnomAD, ainsi que ClinVar. Une absence dans une table reste une donnée manquante. Les observations du ClinGen Evidence Repository sont rapprochées par identifiant de variation ClinVar et gène, avec leur indication, leur provenance et leur statut de rétractation.

Le setup archive toutes les fiches **Released** de ClinGen CSpec avec leur version. Les candidats sont rattachés par gène avec les maladies et modes de transmission publiés. Le fichier `cspec/couverture.json` inventorie, pour chaque fiche et critère, les noms de ressources reconnus dans le texte et leur configuration. Cet inventaire automatique ne constitue pas une validation clinique de chaque exigence. Les prédicteurs et seuils spécifiques, essais fonctionnels, phénotypes détaillés, publications, données de ségrégation supplémentaires et preuves négatives peuvent demander une saisie ou une vérification complémentaire. Les fiches originales restent consultables hors ligne. [ACGS 2026](https://doi.org/10.1136/jmg-2026-111835) · [ClinGen CSpec](https://cspec.genome.network/cspec/)

## Reproduire le kit

La recette PowerShell dans `packaging` utilise le commit vep-rs 74658a2065f9c7f8f21858d7d5abd7aa4c075daa. Les binaires livrés utilisent le code Rust amont. L’orchestration et l’export emploient uniquement la bibliothèque standard de Python. Les tests de non-régression se lancent avec `python -m unittest discover -s tests -v`.
