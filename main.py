import argparse
import os
import re
import sys
import subprocess
import datetime
from pathlib import Path
import pandas as pd 
from Bio import Entrez
import time
import logging
from core.analysis import (process_vsearch_clusters, 
                           generate_final_custom_report, 
                           extract_fasta_sequences, 
                           prepare_deep_analysis_fasta,
                           extract_l1_sequences,
                           finalize_deep_analysis,
                           sanitize_sample_fasta,
                           DataValidationError)

from core.visualize import generate_plots

LOG_FORMAT = "%(asctime)s - %(name)s - %(levelname)s - %(message)s"


def configure_console_logging():
    """Initialize root logger with INFO console output and silence noisy third-party loggers."""
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.DEBUG)
    root_logger.handlers.clear()

    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setLevel(logging.INFO)
    console_handler.setFormatter(logging.Formatter(LOG_FORMAT))
    root_logger.addHandler(console_handler)

    for noisy_lib in ("matplotlib", "PIL", "fontTools"):
        logging.getLogger(noisy_lib).setLevel(logging.WARNING)


def attach_file_logger(log_path: Path):
    """Attach a UTF-8 DEBUG FileHandler once the run directory exists."""
    file_handler = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(logging.Formatter(LOG_FORMAT))
    logging.getLogger().addHandler(file_handler)


def run_external_cmd(cmd: list, step_name: str):
    """Execute an external command and route stdout/stderr to the logging system."""
    logger.debug(f"[{step_name}] Command: {' '.join(cmd)}")
    try:
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        if result.stdout and result.stdout.strip():
            logger.debug(f"[{step_name} stdout]\n{result.stdout.strip()}")
        if result.stderr and result.stderr.strip():
            logger.debug(f"[{step_name} stderr]\n{result.stderr.strip()}")
        return result
    except subprocess.CalledProcessError as e:
        logger.error(f"[{step_name}] Failed with exit code {e.returncode}.")
        if e.stdout and e.stdout.strip():
            logger.error(f"[{step_name} stdout]\n{e.stdout.strip()}")
        if e.stderr and e.stderr.strip():
            logger.error(f"[{step_name} stderr]\n{e.stderr.strip()}")
        raise


configure_console_logging()
logger = logging.getLogger("hpvxhunter")


EXCLUSION_PATTERN = re.compile(
    r'patent|-A/|vaccine|method|quantification|amplification|diagnostic|transcript|splice|primer|probe',
    re.IGNORECASE
)

SCRIPT_DIR = Path(__file__).parent.resolve()
GENBANK_ARCHIVE_PATTERN = re.compile(r"^genbank_\d{4}-\d{2}-\d{2}(\.fasta)?$", re.IGNORECASE)

def parse_arguments():
    # Détermination du chemin absolu du répertoire contenant le script 

    parser = argparse.ArgumentParser(
        description="Computational pipeline for discovering novel human papillomavirus (HPV) sub-lineages.",
        formatter_class=argparse.RawTextHelpFormatter
    )

    # Construction des chemins par défaut absolus
    default_sample_path = SCRIPT_DIR / "test_data" / "test.fasta"

    # Paramètre : --db
    parser.add_argument("--db", type=str, default="pave",
                        help="Reference database to use for the analysis.\n"
                             " - 'pave': loads the default version (2026).\n"
                             " - 'pave_XXXX': loads a specific version (e.g., pave_2026).\n"
                             " - 'genbank': uses the latest downloaded NCBI archive.\n"
                             " - Or specify an absolute path to a custom FASTA file.")
    
    
    # Paramètre : --update_genbank
    parser.add_argument("--update_genbank", action="store_true",
                        help="Forces the pipeline to connect to NCBI API and download the latest sequences into a new timestamped archive.")

    # Paramètre : --sample
    parser.add_argument("--sample", type=str, default=default_sample_path,
                        help="Input sample sequences in FASTA format.\n"
                             "Default: test_data/test.fasta")

    # Paramètre : --run_name 
    parser.add_argument("--run_name", type=str, default=None,
                        help="Name of the run/session. Used for naming outputs.\n"
                             "If not specified, a timestamp-based name will be used.")

    # Paramètre : --deep_analysis
    parser.add_argument("--deep_analysis", action="store_true",
                        help="Runs extra steps for divergent or novel HPV types.")

    # Paramètre : --plot
    parser.add_argument("--plot", type=str, choices=["pdf", "png"], default="png",
                        help="Specifies the format of the plot (pdf or png). Default is 'png'.")

    return parser.parse_args()


def validate_arguments(args):
    """
    Apply domain validation rules and I/O controls
    to the raw parameters parsed by argparse.
    """
    # 1. Validation du fichier Sample
    if not Path(args.sample).is_file():
        logger.critical(f"Sample file '{args.sample}' does not exist.")
        sys.exit(1)

    # 2. Arbre décisionnel strict pour --db (PaVE vs GenBank vs Custom)
    data_dir = (SCRIPT_DIR / "data").resolve()
    raw_db_path = Path(args.db)
    db_input = str(args.db).lower()

    args.is_pave = False
    args.is_genbank = False

    # Cas 1 : Mode PaVE (alias court, pas un fichier FASTA)
    if re.fullmatch(r"pave(_\w+)?", db_input) and not db_input.endswith((".fasta", ".fa", ".fna")) and not raw_db_path.is_file():
        args.is_pave = True
        args.db = db_input
        logger.info(f"PaVE database selected. Version: {db_input}")

    # Cas 2 : Mode GenBank dernière version ("--db genbank")
    elif db_input == "genbank":
        args.is_genbank = True
        args.db = "genbank"

    # Cas 3 : Mode GenBank versionnée par alias ("--db genbank_2026-10-10")
    # ou chemin explicite pointant DANS data/ ("--db data/genbank_2026-10-10.fasta")
    elif (
        (GENBANK_ARCHIVE_PATTERN.fullmatch(db_input) and not raw_db_path.is_file())
        or (
            raw_db_path.is_file()
            and raw_db_path.resolve().parent == data_dir
            and GENBANK_ARCHIVE_PATTERN.fullmatch(raw_db_path.name)
        )
    ):
        args.is_genbank = True
        filename = raw_db_path.name if raw_db_path.suffix.lower() == ".fasta" else f"{raw_db_path.name}.fasta"
        target_archive = data_dir / filename

        if not target_archive.is_file():
            available = [p.stem for p in sorted(data_dir.glob("genbank_*.fasta"), reverse=True)]
            logger.critical(f"GenBank archive '{target_archive}' does not exist. Available versions in data/: {available if available else 'None'}")
            
            sys.exit(1)

        args.db = str(target_archive)

    # Cas 4 : Mode Custom DB (tout autre fichier FASTA existant, même si son nom contient "genbank" ou "pave")
    else:
        if not raw_db_path.is_file():
            logger.critical(f"Database file '{args.db}' does not exist.")
            sys.exit(1)

    # 3. Assainissement du nom de session
    if args.run_name:
        args.run_name = re.sub(r'[^a-zA-Z0-9_-]', '', args.run_name)

    return args




# --- CONFIGURATION NCBI ---
HPV_SEARCH_TERM = (
    '(("Human papillomavirus"[Organism] OR "Human papillomavirus"[All Fields] OR HPV[All Fields]) '
    'AND 7000:10000[Sequence Length]) AND viruses[filter]'
)

def get_remote_genbank_count():
    """Query NCBI to retrieve the number of HPV sequences without downloading them"""
    try:
        with Entrez.esearch(db="nucleotide", term=HPV_SEARCH_TERM, retmax=0) as handle:
            record = Entrez.read(handle)
            return int(record["Count"])
    except Exception as e:
        logger.error(f"Failed to connect to NCBI: {e}")
        return -1

def download_genbank_fasta(output_path, total_count):
    """Streaming I/O : Batch downloading and on-the-fly filtering."""
    with Entrez.esearch(db="nucleotide", term=HPV_SEARCH_TERM, retmax=total_count) as handle:
        record = Entrez.read(handle)
        id_list = record["IdList"]

    batch_size = 500
    kept_sequences = 0
    dropped_sequences = 0
    
    with open(output_path, "w") as f:
        for start in range(0, len(id_list), batch_size):
            end = min(start + batch_size, len(id_list))
            batch_ids = id_list[start:end]
            
            try:
                logger.info(f"Downloading and filtering sequences {start + 1} to {end}...")
                with Entrez.efetch(db="nucleotide", id=batch_ids, rettype="fasta", retmode="text") as handle:
                    # Lecture du flux NCBI ligne par ligne
                    keep_current = False
                    for line in handle:
                        if line.startswith(">"):
                            # Évaluation C-level du header via l'expression régulière
                            if EXCLUSION_PATTERN.search(line):
                                keep_current = False
                                dropped_sequences += 1
                            else:
                                keep_current = True
                                kept_sequences += 1
                                f.write(line)
                        elif keep_current:
                            # Écriture de l'ADN uniquement si le header a été validé
                            f.write(line)
            except Exception as e:
                logger.error(f"Error processing batch {start}-{end}: {e}")
            
            time.sleep(1) # Respect strict des limites NCBI API
            
    logger.info(f"GenBank filtering complete: {kept_sequences} retained, {dropped_sequences} discarded.")
    return kept_sequences

def setup_genbank_db(args):
    """
    Timestamped local GenBank archive manager.
    Enforces offline execution by default and handles initial cold start.
    """
    if args.db != "genbank":
        return args

    data_dir = SCRIPT_DIR / "data"
    data_dir.mkdir(exist_ok=True)
    
    # Court-circuit : Si l'utilisateur pointe explicitement vers un fichier FASTA spécifique via --db
    default_pave_path = str(data_dir / "DB_full.fasta")
    if str(args.db) != default_pave_path and args.db != "genbank":
        if Path(args.db).is_file():
            logger.info(f"Explicit Archive Mode: NCBI synchronization disabled. Using -> {args.db}")
            return args

    # 1. Balayage du répertoire data/ pour répertorier les archives locales existantes (genbank_YYYY-MM-DD.fasta)
    existing_archives = sorted(list(data_dir.glob("genbank_*.fasta")), reverse=True)
    latest_archive = existing_archives[0] if existing_archives else None

    # 2. Évaluation conditionnelle : Déclenchement réseau
    if args.update_genbank or not latest_archive:
        if not latest_archive:
            logger.info("No local GenBank archive detected. Initializing NCBI download...")
        else:
            logger.info("--update_genbank flag detected. Querying the NCBI Entrez API...")
        
        count_remote = get_remote_genbank_count()
        if count_remote == -1:
            logger.critical("Communication failure with the NCBI Entrez API. Process aborted.")
            sys.exit(1)
            
        today_str = datetime.datetime.now().strftime("%Y-%m-%d")
        new_archive_path = data_dir / f"genbank_{today_str}.fasta"
        
        # Court-circuit 1 : Prévention des téléchargements redondants le même jour calendaire
        if new_archive_path.is_file():
            logger.info(f"A timestamped archive already exists for today's date ({new_archive_path.name}). Skipping download.")
            args.db = str(new_archive_path)
            return args

        # --- NOUVEAU COURT-CIRCUIT 2 : Vérification du delta de séquences ---
        if latest_archive and latest_archive.is_file():
            logger.info(f"Counting sequences in the latest local archive ({latest_archive.name})...")
            # Comptage C-level ultra-rapide des lignes d'en-tête FASTA
            with open(latest_archive, 'rb') as f:
                count_local_archive = sum(1 for line in f if line.startswith(b'>'))
            
            # Si le serveur NCBI n'a pas plus de séquences que notre archive existante, on annule l'I/O réseau
            if count_remote <= count_local_archive:
                logger.info(f"NCBI Entrez ({count_remote}) contains no new sequences compared to the local archive ({count_local_archive}). Download skipped.")
                args.db = str(latest_archive)
                return args
            else:
                logger.info(f"Update required: {count_remote - count_local_archive} new sequences detected on NCBI.")
        # ---------------------------------------------------------------------

        nb_downloaded = download_genbank_fasta(new_archive_path, count_remote)
        logger.info(f"New GenBank archive generated: {new_archive_path.name} ({nb_downloaded} valid sequences).")
        args.db = str(new_archive_path)

        return args
    

def run_post_processing(args, analyze_dir, final_dir, vsearch_classic, vsearch_non_official, out_csv):
    """
    Post-alignment routing architecture.
    Executes the appropriate VSEARCH subprocesses based on the target database.
    """
    excel_file = final_dir / f"{args.run_name}_results.xlsx"

    try:
        # BRANCHE 1 : PAVE 
        if args.is_pave:
            logger.info("Primary analysis based on PaVE database.")
            process_vsearch_clusters(
                vsearch_classic_file=vsearch_classic, 
                vsearch_non_official_file=vsearch_non_official,
                out_csv=out_csv, 
                analyze_dir=analyze_dir, 
                db_fasta=args.db_classic, 
                sample_fasta=args.sample,
                excel_out=excel_file,
                is_genbank=False
            )

        # BRANCHE 2 : GENBANK (Avec contre-alignement sur PaVE)
        elif args.is_genbank:
            logger.info("Main analysis based on GenBank database (cross-aligned with PaVE).")
            genbank_matches_fasta = analyze_dir / "genbank_matches.fasta"
            besthit_genbank_match_tsv = analyze_dir / "besthit_genbank_match.tsv"

            # Étape A: Parsing initial
            process_vsearch_clusters(
                vsearch_classic_file=vsearch_classic,
                vsearch_non_official_file=None,
                out_csv=out_csv, 
                analyze_dir=analyze_dir, 
                db_fasta=args.db_classic, 
                sample_fasta=args.sample,
                is_genbank=True 
            )

            # Étape B: Extraction des séquences GenBank matchées
            extract_fasta_sequences(
                tsv_path=out_csv,
                fasta_in_path=args.db_classic,
                fasta_out_path=genbank_matches_fasta
            )

            # Étape C: Contre-alignement sur PaVE
            pave_reference = str(SCRIPT_DIR / "data" / "pave_classic_2026.fasta")
            vsearch_cmd_2 = [
                "vsearch", "--usearch_global", str(genbank_matches_fasta),
                "--db", pave_reference, "--id", "0", "--maxaccepts", "1",
                "--threads", "8", "--blast6out", str(besthit_genbank_match_tsv)
            ]
            subprocess.run(vsearch_cmd_2, check=True)

            # Étape D: Jointure
            generate_final_custom_report(
                tsv_one_path=out_csv,
                tsv_two_path=besthit_genbank_match_tsv,
                excel_out=excel_file,
                format_mode="compact"
            )

        # BRANCHE 3 : CUSTOM DB (Alignement direct sur Custom + PaVE, sans remapping)
        else:
            logger.info("Main analysis based on Custom database (merged with PaVE).")
            process_vsearch_clusters(
                vsearch_classic_file=vsearch_classic,
                vsearch_non_official_file=None,
                out_csv=out_csv, 
                analyze_dir=analyze_dir, 
                db_fasta=args.db_classic, 
                sample_fasta=args.sample,
                excel_out=excel_file,
                is_genbank=True 
            )

    except subprocess.CalledProcessError as e:
        logger.critical(f"VSEARCH subprocess execution failed (exit code: {e.returncode}).")
        sys.exit(1)



def merge_custom_with_pave(custom_fasta: Path, pave_fasta: Path, output_fasta: Path) -> Path:
    """Concatenate pave_classic and user custom FASTA into a temporary database."""
    with open(output_fasta, "w", encoding="utf-8") as out_f:
        for src_path in (pave_fasta, custom_fasta):
            with open(src_path, "r", encoding="utf-8") as in_f:
                content = in_f.read().strip()
                if content:
                    out_f.write(content + "\n")
    return output_fasta


def run_deep_analysis(args, analyze_dir, final_dir):
    """
    Execute in-depth L1 gene analysis if divergent types were detected during primary analysis.
    """
    # 1. Évaluation de la première porte logique (L'option utilisateur)
    if not args.deep_analysis or not args.is_pave:
        return

    # Utilisation stricte de pathlib pour la résolution des chemins
    probable_newtypes_txt = analyze_dir / "probable_newtypes.txt"
    scripts_dir = SCRIPT_DIR / "scripts"

    # 2. Évaluation de la seconde porte logique (Existence du fichier déclencheur)
    if probable_newtypes_txt.is_file():
        logger.info("Deep analysis of divergent types initiated.")

        # Préparation des chemins via l'opérateur de surcharge /
        prob_newtypes_fasta = analyze_dir / f"{args.run_name}_prob_newtypes.fasta"
        puma_results_dir = analyze_dir / f"{args.run_name}_puma_results"
        samples_l1_fasta = analyze_dir / f"{args.run_name}_samples_L1.fasta"
        db_full_l1 = SCRIPT_DIR / "data" / "DB_full_L1.fasta"
        sample_l1_besthit = analyze_dir / f"{args.run_name}_sample_L1.besthit.tsv"
        result_deep_xlsx = final_dir / f"{args.run_name}_result_deep_analysis.xlsx"

        try:
            # Étape 1 : Extraction des séquences entières filtrées (Remplace catch_new.pl)
            prepare_deep_analysis_fasta(
                fasta_in_path=args.sample,
                id_list_path=probable_newtypes_txt,
                fasta_out_path=prob_newtypes_fasta
            )

            # Étape 2 : Création du dossier et exécution de PUMA
            # (PUMA est un outil externe écrit en Python, le subprocess est pertinent ici)
            puma_results_dir.mkdir(parents=True, exist_ok=True)
            script_puma = scripts_dir / "puma" / "scripts" / "run_puma.py"
            puma_data_dir = scripts_dir / "puma" / "data_dir"
            subprocess.run(["python3", str(script_puma), "-i", str(prob_newtypes_fasta), 
                            "-d", str(puma_data_dir), "-o", str(puma_results_dir)], check=True)
            # Étape 3 : Isolement du gène L1 (Remplace cut_L1.pl)
            extract_l1_sequences(
                puma_results_dir=puma_results_dir,
                output_fasta=samples_l1_fasta
            )

            # Étape 4 : Ré-alignement ciblé sur L1 (Outil externe, reste en subprocess)
            vsearch_cmd_3 = [
                "vsearch",
                "--usearch_global", str(samples_l1_fasta),
                "--db", str(db_full_l1),
                "--id", "0",
                "--maxaccepts", "1",
                "--threads", "8",
                "--blast6out", str(sample_l1_besthit)
            ]
            subprocess.run(vsearch_cmd_3, check=True)

            # Étape 5 : Calcul des distances et génération du TSV
            finalize_deep_analysis(
                vsearch_l1_file=sample_l1_besthit,
                output_excel=result_deep_xlsx
            )
        except subprocess.CalledProcessError:
            logger.error("Deep analysis aborted due to an external tool error (see details above).")
            pass

# ==========================================
# ZONE D'EXÉCUTION PRINCIPALE (MAIN)
# ==========================================
if __name__ == "__main__":
    
    # 1. Initialisation et validation
    args_bruts = parse_arguments()
    args_valides = validate_arguments(args_bruts)

    
    # 2. Synchronisation GenBank (Protégée)
    args_finaux = args_valides
    if args_finaux.is_genbank and str(args_finaux.db).lower() == "genbank":
        args_finaux = setup_genbank_db(args_valides)

        
    # Sécurité ultime au cas où la fonction renverrait quand même du vide
    if args_finaux is None:
        args_finaux = args_valides

    # 3. Nom de session par défaut
    if not args_finaux.run_name:
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S") 
        args_finaux.run_name = f"run_{timestamp}"

    # 4. Création des répertoires de travail
    run_dir = SCRIPT_DIR / "results" / args_finaux.run_name
    
    analyze_dir = run_dir / "intermediates" 
    final_dir = run_dir / "reports"
    
    analyze_dir.mkdir(parents=True, exist_ok=True)
    final_dir.mkdir(parents=True, exist_ok=True)

    
    # Initialisation du fichier de log dédié au run
    log_file = run_dir / f"{args_finaux.run_name}.log"
    attach_file_logger(log_file)
    logger.info(f"Run initialized: {args_finaux.run_name}")
    logger.info(f"Log file: {log_file}")
    logger.debug(f"CLI invocation: {' '.join(sys.argv)}")
    logger.info(f"Input sample: {args_finaux.sample}")
    logger.info(f"Target database: {args_finaux.db}")


    # 5. Définition des fichiers intermédiaires
    out_csv = analyze_dir / f"results_{args_finaux.run_name}.tsv"
    vsearch_out = analyze_dir / f"{args_finaux.run_name}_sample.tsv"

    sanitized_sample = analyze_dir / f"{args_finaux.run_name}_sanitized_sample.fasta"
    try:
        logger.info("Sequence sanitization and removal of invalid nucleotides.")
        sanitize_sample_fasta(args_finaux.sample, sanitized_sample)
    except DataValidationError as e:
        logger.critical(str(e))
        sys.exit(1)

    # 6. Alignement VSEARCH 
    logger.info(f"Starting VSEARCH sequence alignment for run: {args_finaux.run_name}")
    
    # DÉFINITION LOCALE DES CHEMINS (AVEC VERSIONING PAVE ET GENBANK)
    data_dir = SCRIPT_DIR / "data"
    is_pave_mode = args_finaux.is_pave
    is_genbank_mode = args_finaux.is_genbank

    if is_pave_mode:
        version_suffix = str(args_finaux.db).lower().replace("pave", "") or "_2026"
        db_classic_path = data_dir / f"pave_classic{version_suffix}.fasta"
        db_non_official_path = data_dir / f"pave_non_official{version_suffix}.fasta"

        if not db_classic_path.exists() or not db_non_official_path.exists():
            logger.critical(f"Error: PaVE reference files not found ({db_classic_path.name} or {db_non_official_path.name})")
            sys.exit(1)

    elif is_genbank_mode:
        if str(args_finaux.db).lower() == "genbank":
            archives = sorted(list(data_dir.glob("genbank_*.fasta")), reverse=True)
            db_classic_path = archives[0] if archives else data_dir / "genbank_database.fasta"
        else:
            db_classic_path = Path(args_finaux.db)
        db_non_official_path = None

    else:
        pave_classic_ref = data_dir / "pave_classic_2026.fasta"
        if not pave_classic_ref.exists():
            logger.critical(f"Error: Reference file not found ({pave_classic_ref.name})")
            sys.exit(1)
        merged_db_path = analyze_dir / f"{args_finaux.run_name}_custom_plus_pave.fasta"
        logger.info(f"Merging custom DB ({Path(args_finaux.db).name}) with {pave_classic_ref.name}...")
        db_classic_path = merge_custom_with_pave(Path(args_finaux.db), pave_classic_ref, merged_db_path)
        db_non_official_path = None


    try:
        if is_pave_mode:
            vsearch_classic = analyze_dir / f"{args_finaux.run_name}_classic.tsv"
            vsearch_non_official = analyze_dir / f"{args_finaux.run_name}_msk.tsv"

            vsearch_classic_cmd = [
                "vsearch", "--usearch_global", str(sanitized_sample), "--db", str(db_classic_path),
                "--id", "0", "--maxaccepts", "1", "--threads", "8", "--blast6out", str(vsearch_classic)
            ]
            vsearch_non_official_cmd = [
                "vsearch", "--usearch_global", str(sanitized_sample), "--db", str(db_non_official_path),
                "--id", "0", "--maxaccepts", "1", "--threads", "8", "--blast6out", str(vsearch_non_official)
            ]

            run_external_cmd(vsearch_classic_cmd, "VSEARCH PaVE classic")
            run_external_cmd(vsearch_non_official_cmd, "VSEARCH PaVE non-official")
            logger.info("PaVE alignment completed successfully.")
        else:
            vsearch_classic = analyze_dir / f"{args_finaux.run_name}_sample.tsv"
            vsearch_non_official = None

            vsearch_cmd = [
                "vsearch", "--usearch_global", str(sanitized_sample), "--db", str(db_classic_path),
                "--id", "0", "--maxaccepts", "1", "--threads", "8", "--blast6out", str(vsearch_classic)
            ]
            run_external_cmd(vsearch_cmd, "VSEARCH single-search")
            logger.info("Single alignment completed successfully.")

    except FileNotFoundError:
        logger.critical("'vsearch' executable not found in the system PATH.")
        sys.exit(1)
    except subprocess.CalledProcessError as e:
        logger.critical(f"VSEARCH execution failed (exit code: {e.returncode}).")
        sys.exit(1)

            
    except FileNotFoundError:
        logger.critical("[ERROR] 'vsearch' executable not found or not present in the system PATH.")
        sys.exit(1)
    except subprocess.CalledProcessError as e:
        logger.critical(f"[ERROR] VSEARCH execution failed (exit code: {e.returncode}).")
        sys.exit(1)

    # Redirection de l'argument vers le fichier nettoyé pour la suite du pipeline
    args_finaux.sample = str(sanitized_sample)

    # --- ATTACHEMENT DES VARIABLES POUR LE POST-PROCESSING ---
    args_finaux.is_pave = is_pave_mode
    args_finaux.is_genbank = is_genbank_mode
    args_finaux.db_classic = db_classic_path
    args_finaux.db_non_official = db_non_official_path
    # ---------------------------------------------------------

    # 7. Post-Processing et Rapports
    run_post_processing(args_finaux, analyze_dir, final_dir, vsearch_classic, vsearch_non_official, out_csv)

    # 8. Analyse approfondie (PUMA / L1)
    run_deep_analysis(args_finaux, analyze_dir, final_dir)

 # ======= FINAL PLOTS =======
    if args_finaux.is_pave:
        excel_results = final_dir / f"{args_finaux.run_name}_results.xlsx"
        if excel_results.exists():
            logger.info(f"Generating distribution plots ({args_finaux.plot})...")
            generate_plots(
                excel_file=excel_results,
                session_name=args_finaux.run_name,
                output_dir=final_dir,
                fmt=args_finaux.plot,
                mode="compact"
            )
            logger.info(f"Plots saved in: {final_dir}")
        else:
            logger.warning("PaVE results Excel file not found. Skipping plot generation.")
    else:
        logger.info("Custom/GenBank run detected. Plot generation is exclusive to PaVE (skipping).")

    logger.info("Pipeline execution completed successfully.")