from mab_usage import UsageJob
import boto3
import os
import subprocess
import json
import re
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
# from bs4 import BeautifulSoup
import pandas as pd
from send_email import send_email_without_attachment
from gen_presign_url import generate_presigned_url, shorten_url
import mimetypes

# Initialize S3 client
s3_client = boto3.client('s3')

# Global list to track downloaded folders
downloaded_folders = []

MAX_PARALLEL_JOBS = 8
BRESEQ_THREADS_PER_JOB = 6
log_lock = threading.Lock()

log_file_path = '/home/ark/MAB/breseq/processed_folders.log'
failed_log_file_path = '/home/ark/MAB/breseq/failed_folders.log'

speciesDict = {"Pseudomonas fluorescens SBW25": "GCA_931907645.1",
                "Escherichia coli K-12 MG1655": "GCA_000005845.2",
               "Bacillus subtilis 168": "GCA_000009045.1",
               "Pseudomonas aeruginosa PAO1": "GCA_000006765.1"}

users = ['ark', 'vaughn.cooper', 'jbarrick', 'distdev', 'ammatela',
         'cws43', 'nac209', 'dnelson1', 'frotis', 'foley', 'cruhe1', 'ondecka', 'smueller1',
         'eostrow', 'gfd5230', 'sls6550', 'mische.holland', 'deckland07',
         'dna', 'teralevin', 'dnf10', 'fr980', 'sian.owen', 'apurdy', 'ttashjian',
         'kwetzel', 'shiva.sghpr', 'michael_edgar', 'hzi20', 'anc9007', 'anc907', 'kje5419',
         'mxm6884', 'yabingli', 'adg223', 'mfn5289',
         'jbg6290', 'Jzs6897', 'aav5319', 'mfi5109', 'nbt5288', 'ejl5653',
         'lff5235', 'lff5235', 'sdl5483', 'Adb344', 'yab87', 'kcm5669', 'ampofomichaelosei',
         'sls6550', 'akp5549', 'shuchiburad2002', 'amp7390', 'mmv5656', 'jsimasb', 'KEL269', "eos10"]

app = "breseq"

preset_dir = "/home/ark/MAB/breseq/fastq_presets"


def validate_fastq_file(fastq_path):
    """
    Basic FASTQ integrity check.

    Returns:
        (True, None) if valid
        (False, error_message) if invalid
    """

    if not fastq_path:
        return False, "FASTQ path is missing"

    if not os.path.exists(fastq_path):
        return False, f"FASTQ file does not exist: {fastq_path}"

    if os.path.getsize(fastq_path) == 0:
        return False, f"FASTQ file is empty: {fastq_path}"

    # For plain FASTQ only. gzipped FASTQs are not line-count checked here.
    if fastq_path.endswith(".gz"):
        return True, None

    with open(fastq_path, "r", errors="replace") as f:
        line_count = sum(1 for _ in f)

    if line_count % 4 != 0:
        return False, (
            f"FASTQ appears incomplete/corrupt: {fastq_path}. "
            f"Line count is {line_count}, which is not divisible by 4."
        )

    return True, None

def extract_form_data(folder_path):
    app = "breseq"
    form_file = os.path.join(folder_path, "form-data.txt")
    email = reference = accession = poly = species = None
    if os.path.exists(form_file):
        with open(form_file, "r") as f:
            for line in f:
                if re.search("Email", line):
                    email = line.strip().split(" ", 1)[1]
                elif re.search("FASTQMode", line):
                    fastq_mode = line.strip().split(" ")[1]
                elif re.search("FASTQPreset", line):
                    fastq_preset = line.strip().split(" ")[1]
                elif re.search("SpeciesPreset", line):
                    species = " ".join(line.rstrip().split(" ")[1:])
                elif re.search("Accession", line):
                    accession = line.strip().split(" ")[1]
                elif re.search("ReferenceFile", line):
                    reference = line.strip().split(" ")[1]
                elif re.search("Polymorphic", line):
                    poly = " ".join(line.strip().split(" ", 2)[1:])
                elif re.search("ForwardReads", line):
                    fwd = line.strip().split(" ")[1]
                elif re.search("ReverseReads", line):
                    rev = line.strip().split(" ")[1]
                elif re.search("evolving", line):
                    app = "evolvingstem"

    if app == "evolvingstem":
        if fastq_mode == "preset":
            fwd = f"{fastq_preset}_fwdpaired.fastq.gz"
            rev = f"{fastq_preset}_revpaired.fastq.gz"
            fwd_path = os.path.join(preset_dir, fwd)
            rev_path = os.path.join(preset_dir, rev)
        else:
            fwd_path = os.path.join(folder_path, fwd)
            rev_path = os.path.join(folder_path, rev)
    else:
        fwd_path = os.path.join(folder_path, fwd)
        rev_path = os.path.join(folder_path, rev)

    if reference != "N/A":
        referenceFile = os.path.join(folder_path, reference)

    elif accession != "N/A":
        os.system(f"/home/ark/MAB/bin/breseq-local/bit2local.sh -a {accession} -o {folder_path}")
        reference = accession + ".gb"
        referenceFile = os.path.join(folder_path, reference)

    elif species != "N/A":
        speciesAcc = speciesDict[species]
        referenceFile = f"/home/ark/MAB/breseq/references/{speciesAcc}.gb"

    else:
        referenceFile = "None"

    return email, referenceFile, poly, fwd_path, rev_path, app


def generate_mutation_json(output_dir):
    """
    Generate mutation_predictions.json from breseq output.gd
    """

    output_dir = Path(output_dir)
    gd_file = output_dir / "output" / "output.gd"
    json_file = output_dir / "mutation_predictions.json"

    if not gd_file.exists():
        print(f"[mutation-json] ERROR: {gd_file} not found")
        return False

    mutations = []

    with open(gd_file) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue

            parts = line.strip().split("\t")
            record_type = parts[0]

            # Only real mutation records
            if record_type not in {"SNP", "DEL", "INS", "SUB", "AMP", "MOB", "INV", "CON"}:
                continue

            try:
                seq_id = parts[2]
                position = int(parts[3])
            except (IndexError, ValueError):
                continue

            # Parse key=value fields
            info = {}
            for field in parts[4:]:
                if "=" in field:
                    k, v = field.split("=", 1)
                    info[k] = v

            mutations.append({
                "seq_id": seq_id,
                "position": position,
                "mutation": info.get("mutation", record_type),
                "annotation": info.get("annotation", ""),
                "gene": info.get("gene", ""),
                "description": info.get("product", "")
            })

    with open(json_file, "w") as f:
        json.dump(mutations, f, indent=2)

    print(f"[mutation-json] Wrote {len(mutations)} mutations → {json_file}")
    return True


def load_seen_folders(log_path):
    if os.path.exists(log_path):
        with open(log_path, 'r') as f:
            return set(line.strip() for line in f)
    return set()

def append_seen_folder(log_path, folder):
    with log_lock:
        with open(log_path, 'a') as f:
            f.write(folder + '\n')

def list_folders_in_bucket(bucket_name):
    paginator = s3_client.get_paginator('list_objects_v2')
    response_iterator = paginator.paginate(Bucket=bucket_name)

    folders = set()
    for page in response_iterator:
        for obj in page.get("Contents", []):
            key = obj["Key"]
            if key.endswith("form-data.txt"):
                parts = key.split('/')
                if len(parts) >= 3:
                    user = parts[0]
                    subfolder = parts[1]
                    if user in users:
                        folders.add(f"{user}/{subfolder}/")
    return sorted(folders)

def list_user(bucket_name):
    paginator = s3_client.get_paginator('list_objects_v2')
    response_iterator = paginator.paginate(Bucket=bucket_name)
    user = 'unknown'

    for page in response_iterator:
        for obj in page.get("Contents", []):
            key = obj["Key"]
            if key.endswith("form-data.txt"):
                parts = key.split('/')
                print(f"Processing key: {key}")
                if len(parts) >= 3:
                    user = parts[0]
    return user


def download_s3_folder(bucket_name, s3_folder, local_folder):
    os.makedirs(local_folder, exist_ok=True)

    paginator = s3_client.get_paginator("list_objects_v2")

    for page in paginator.paginate(Bucket=bucket_name, Prefix=s3_folder):
        for obj in page.get("Contents", []):
            key = obj["Key"]

            # 🚫 SKIP DIRECTORY MARKERS AND PREFIX ITSELF
            if key == s3_folder or key == f"{s3_folder}/" or key.endswith("/"):
                continue

            relative_path = os.path.relpath(key, s3_folder)

            # 🚫 SAFETY: skip "." just in case
            if relative_path in (".", ""):
                continue

            local_file_path = os.path.join(local_folder, relative_path)
            os.makedirs(os.path.dirname(local_file_path), exist_ok=True)

            print(f"Downloading s3://{bucket_name}/{key} → {local_file_path}")

            s3_client.download_file(bucket_name, key, local_file_path)


def find_fastq_files(folder_path):
    fastq_files = [os.path.join(folder_path, f) for f in os.listdir(folder_path) 
                if f.endswith('.fastq') or f.endswith('.fastq.gz')]
    return fastq_files


def run_breseq_command(folder_path, fwd, rev, output_dir, poly, gbk_file, threads=BRESEQ_THREADS_PER_JOB):
    """
    Run breseq with either single-end or paired-end reads.
    """

    os.makedirs(output_dir, exist_ok=True)

    # Resolve FASTQ paths
    # fwd_path = os.path.join(folder_path, fwd)
    fastq_files = [fwd]

    if rev and rev != "N/A":
        # rev_path = os.path.join(folder_path, rev)
        fastq_files.append(rev)

    # ---- sanity checks (fail early, not later) ----
    for f in fastq_files + [gbk_file]:
        if not os.path.exists(f):
            raise FileNotFoundError(f"Missing required file: {f}")

    # ---- build breseq command SAFELY (LIST, not string) ----
    cmd = [
        "breseq",
        "-j", str(threads),
        "-l", "70",
        "-o", output_dir,
        "-r", gbk_file,
    ]

    # add polymorphism mode if needed
    if poly != "clonal":
        cmd.insert(1, "--polymorphism-prediction")

    # add FASTQs
    cmd.extend(fastq_files)

    print("[breseq] Running:")
    print(" ".join(cmd))

    # ---- run inside conda env WITHOUT bash -c ----
    full_command = [
        "/home/ark/miniconda3/bin/conda",
        "run",
        "-n",
        "breseq_env",
        *cmd
    ]

    result = subprocess.run(full_command, capture_output=True, text=True)

    if result.returncode != 0:
        print(f"[breseq] ERROR in {folder_path}")
        print(result.stderr)
        return False

    # ---- verify output actually exists (prevents cascade failures) ----
    gd_file = os.path.join(output_dir, "output", "output.gd")
    if not os.path.exists(gd_file):
        print(f"[breseq] FAILED — missing output.gd in {output_dir}")
        return False

    mode = "paired-end" if len(fastq_files) == 2 else "single-end"
    print(f"[breseq] Success ({mode}) → {output_dir}")
    return True



def run_samtools_command(output_dir):
    bam_file = os.path.join(output_dir, "data", "reference.bam")
    coverage_file = os.path.join(output_dir, "data", "coverage.txt")

    if not os.path.exists(bam_file):
        print(f"Error: reference.bam not found in {bam_file}")
        return None

    # Run samtools depth command
    command = f"samtools depth -a {bam_file} > {coverage_file}"
    result = subprocess.run(command, shell=True, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"Error running samtools: {result.stderr}")
        return None
    else:
        print(f"Samtools depth ran successfully.")
    return coverage_file


# def extract_mutations(output_dir):
#     """
#     Parse breseq output/index.html and write mutation_predictions.json
#
#     We now:
#       * treat column 1 (second <td>) as seq_id
#       * write "seq_id" into the JSON
#       * keep backward-compatibility with 6-column tables (no seq_id)
#     """
#     html_file_path = os.path.join(output_dir, "output", "index.html")
#
#     if not os.path.exists(html_file_path):
#         print(f"Error: index.html not found at {html_file_path}")
#         return
#
#     with open(html_file_path, "r", encoding="utf-8") as f:
#         soup = BeautifulSoup(f.read(), "html.parser")
#
#     mutation_table = None
#     for table in soup.find_all("table"):
#         if table.find("th", string="Predicted mutations"):
#             mutation_table = table
#             break
#
#     if mutation_table is None:
#         print("Error: Could not find mutation table.")
#         return
#
#     rows = mutation_table.find_all("tr", class_="normal_table_row")
#     print(f"Found {len(rows)} mutation rows")
#
#     data = []
#
#     for row in rows:
#         cols = row.find_all("td")
#         n = len(cols)
#         if n < 6:
#             print("Skipping row with too few columns:", n)
#             continue
#
#         # Column layout in your breseq HTML:
#         # n == 6 : evidence | position | mutation | annotation | gene | description
#         # n >= 7: evidence | seq_id  | position | mutation   | annotation | gene | description
#         evidence = cols[0].get_text(strip=True)
#
#         if n == 6:
#             seq_id = None
#             pos = cols[1].get_text(strip=True).replace(",", "")
#             mut = cols[2].get_text(strip=True)
#             annotation = cols[3].get_text(strip=True)
#             gene = cols[4].get_text(strip=True)
#             description = cols[5].get_text(strip=True)
#         else:
#             seq_id = cols[1].get_text(strip=True)
#             pos = cols[2].get_text(strip=True).replace(",", "")
#             mut = cols[3].get_text(strip=True)
#             annotation = cols[4].get_text(strip=True)
#             gene = cols[5].get_text(strip=True)
#             description = cols[6].get_text(strip=True)
#
#         data.append({
#             "evidence": evidence,
#             "seq_id": seq_id,
#             "position": pos,
#             "mutation": mut,
#             "annotation": annotation,
#             "gene": gene,
#             "description": description,
#         })
#
#     out_json = os.path.join(output_dir, "mutation_predictions.json")
#     with open(out_json, "w", encoding="utf-8") as f:
#         json.dump(data, f, indent=4, ensure_ascii=False)
#
#     print(f"Wrote {len(data)} mutations to {out_json}")


def calculate_coverage_averages(coverage_file, output_dir):
    averages_file = os.path.join(output_dir, "averages.csv")

    if not os.path.exists(coverage_file):
        print(f"Error: coverage.txt not found in {coverage_file}")
        return
    
    df = pd.read_csv(coverage_file, sep="\t", header=None, names=["ID", "Index", "Value"])
    averages = []
    chunk_size = 1000

    for i in range(0, len(df), chunk_size):
        chunk = df.iloc[i:i + chunk_size]
        avg = round(chunk["Value"].mean(), 2)
        averages.append((i + 1, i + len(chunk), avg))
    
    averages_df = pd.DataFrame(averages, columns=["Start Row", "End Row", "Average Value"])
    averages_df.to_csv(averages_file, index=False)
    print(f"Coverage averages saved to {averages_file}")


# def upload_directory_to_s3(bucket_name, s3_folder, local_directory):
#     s3_client = boto3.client('s3')
#
#     for root, dirs, files in os.walk(local_directory):
#         for filename in files:
#             local_file_path = os.path.join(root, filename)
#
#             # Build the S3 key path relative to the directory being uploaded
#             relative_path = os.path.relpath(local_file_path, local_directory)
#             s3_key = os.path.join(s3_folder, "output", relative_path).replace("\\", "/")
#
#             print(f"Uploading {local_file_path} to s3://{bucket_name}/{s3_key}")
#             s3_client.upload_file(local_file_path, bucket_name, s3_key)
#
def upload_file_to_s3(bucket_name, s3_folder, local_file):
    s3_key = os.path.join(s3_folder, os.path.basename(local_file))
    s3_client.upload_file(local_file, bucket_name, s3_key)
    print(f"Uploaded {local_file} to s3://{bucket_name}/{s3_key}")

def upload_directory_with_mime(local_dir, bucket, prefix):

    s3 = boto3.client('s3')
    import mimetypes
    import os

    if not os.path.isdir(local_dir):
        raise RuntimeError(f"HTML output directory does not exist: {local_dir}")

    for root, _, files in os.walk(local_dir):
        for filename in files:
            file_path = os.path.join(root, filename)

            # RELATIVE path inside output/
            relative_path = os.path.relpath(file_path, local_dir)

            # FINAL S3 KEY (NO LOCAL PATHS)
            s3_key = f"{prefix}/{relative_path}".replace("\\", "/")

            content_type, _ = mimetypes.guess_type(file_path)
            if content_type is None:
                content_type = "binary/octet-stream"

            print(f"Uploading {file_path} → s3://{bucket}/{s3_key}")

            s3.upload_file(
                Filename=file_path,
                Bucket=bucket,
                Key=s3_key,
                ExtraArgs={
                    "ContentType": content_type,
                    "ContentDisposition": "inline"
                }
            )

def s3_key_exists(bucket_name, key):
    try:
        s3_client.head_object(Bucket=bucket_name, Key=key)
        return True
    except s3_client.exceptions.ClientError as e:
        error_code = e.response.get("Error", {}).get("Code", "")
        if error_code in ("404", "NoSuchKey", "NotFound"):
            return False
        raise


def process_s3_folder(s3_folder, bucket_name, local_base_dir, base_output_dir):
    """
    Process one S3 submission folder end-to-end.

    This function is designed to be run concurrently by ThreadPoolExecutor.
    Each invocation uses unique local/output paths derived from s3_folder.
    """
    with UsageJob("breseq", s3_folder, f"s3://{bucket_name}",
                  log_path="/home/ark/MAB/bin/cronlogs/breseqapp_cron.log") as usage:
        try:
            print(f"Processing S3 folder: {s3_folder}")

            local_folder = os.path.join(local_base_dir, s3_folder)
            print(f"Local folder path: {local_folder}")

            download_s3_folder(bucket_name, s3_folder, local_folder)

            # Extract form data and send notification email
            email, referenceFile, poly, fwd, rev, app = extract_form_data(local_folder)
            if email:
                if app == "evolvingstem":
                    subject = f"Data received for your variant-calling analysis"
                    body = (
                        f"Hi,\n\n"
                        "We have received your sequencing data.\n"
                        "You will recieve another email once the results are ready.\n\n"
                        "If you have any questions, feel free to reach out.\n\n"
                        "Best regards,\nEvolvingSTEM Team\n"
                    )
                    sender_email = "binfo@midauthorbio.com"
                    send_email_without_attachment(
                        sender_email=sender_email,
                        recipient_email=email,
                        subject=subject,
                        body=body
                    )
                else:
                    subject = f"Data received for your variant-calling analysis"
                    body = (
                        f"Hi,\n\n"
                        "We have received your sequencing data.\n"
                        "You will recieve another email once the results are ready.\n\n"
                        "If you have any questions, feel free to reach out.\n\n"
                        "Best regards,\nMAB Team\n"
                    )
                    sender_email = "binfo@midauthorbio.com"
                    send_email_without_attachment(
                        sender_email=sender_email,
                        recipient_email=email,
                        subject=subject,
                        body=body
                    )
            else:
                print(f"No valid form-data.txt found or missing email/name in: {local_folder}")

            # fastq_files = find_fastq_files(local_folder)
            print(f"FASTQ files found: {fwd, rev}")

            fastq_ok = True
            fastq_errors = []

            for fastq_path in [fwd, rev]:
                if fastq_path and fastq_path != "N/A":
                    ok, err = validate_fastq_file(fastq_path)
                    if not ok:
                        fastq_ok = False
                        fastq_errors.append(err)

            if not fastq_ok:
                usage.fail("FASTQ validation failed: " + "; ".join(fastq_errors))
                print("[FASTQ-CHECK] FAILED")
                for err in fastq_errors:
                    print(f"[FASTQ-CHECK] {err}")

                append_seen_folder(failed_log_file_path, s3_folder)
                print(f"[FAILED] Added to failed folders log: {s3_folder}")
                return False

            # Define output directory
            output_dir = os.path.join(base_output_dir, s3_folder)
            # os.system(f"mkdir -p {output_dir}")
            print(f"Output directory path: {output_dir}")

            breseq_success = False

            gd_file = os.path.join(output_dir, "output", "output.gd")

            # Skip breseq only if real breseq output exists
            if not os.path.exists(gd_file):
                print("Valid breseq output not found. Running Breseq.")

                if fwd and rev:
                    print("Running breseq with paired-end reads")
                    breseq_success = run_breseq_command(
                        local_folder,
                        fwd,
                        rev,
                        output_dir,
                        poly,
                        referenceFile,
                        threads=BRESEQ_THREADS_PER_JOB
                    )

                elif fwd:
                    print("Running breseq with single-end reads")
                    breseq_success = run_breseq_command(
                        local_folder,
                        fwd,
                        None,
                        output_dir,
                        poly,
                        referenceFile,
                        threads=BRESEQ_THREADS_PER_JOB
                    )

                else:
                    usage.fail("No forward reads found")
                    print("No forward reads found — skipping breseq")
                    append_seen_folder(failed_log_file_path, s3_folder)
                    print(f"[FAILED] Added to failed folders log: {s3_folder}")
                    return False

            else:
                print("Valid breseq output found. Skipping Breseq.")
                breseq_success = True

            if not breseq_success:
                usage.fail("breseq command failed; see the worker log")
                print(f"[FAILED] breseq failed for {s3_folder}")
                append_seen_folder(failed_log_file_path, s3_folder)
                print(f"[FAILED] Added to failed folders log: {s3_folder}")
                return False

            outtar = ''
            # Proceed to mutation extraction and coverage calculations
            if os.path.exists(output_dir):
                print(f"Processing output directory: {output_dir}")

                # Mutation file extraction (from breseq output.gd → JSON)
                mutation_file = os.path.join(output_dir, "mutation_predictions.json")

                if not os.path.exists(mutation_file):
                    print("[mutation-json] Missing → generating from output.gd")
                    success = generate_mutation_json(output_dir)

                    if not success:
                        print("[mutation-json] FAILED to generate mutation JSON")
                else:
                    print(f"[mutation-json] Found existing mutation file: {mutation_file}")

                # Coverage file processing
                # coverage_file = os.path.join(output_dir, "data", "coverage.txt")
                coverage_file = run_samtools_command(output_dir)
                if coverage_file and os.path.exists(coverage_file):
                    print(f"Coverage file exists: {coverage_file}")
                else:
                    print(f"Coverage file does not exist: {coverage_file}")

                # Averages file creation
                averages_file = os.path.join(output_dir, "averages.csv")
                if coverage_file:
                    calculate_coverage_averages(coverage_file, output_dir)
                    if os.path.exists(averages_file):
                        print(f"Averages file exists: {averages_file}")
                    else:
                        print(f"Averages file does not exist: {averages_file}")

                # Averages file creation
                bam_file = os.path.join(output_dir, "data", "reference.bam")
                if os.path.exists(bam_file):
                    print(f"BAM file exists: {bam_file}")
                else:
                    print(f"BAM file does not exist: {bam_file}")

                # Averages file creation
                bai_file = os.path.join(output_dir, "data", "reference.bam.bai")
                if os.path.exists(bai_file):
                    print(f"BAM file exists: {bai_file}")
                else:
                    print(f"BAM file does not exist: {bai_file}")

                # Attempt to upload files to S3
                print("Starting upload to S3...")
                if os.path.exists(output_dir):
                    print(f"Uploading output dir: {output_dir.rstrip('/')}")
                    breseq_html_dir = os.path.join(output_dir, "output")

                    upload_directory_with_mime(
                        breseq_html_dir,
                        bucket_name,
                        f"{s3_folder}output"
                    )

                    # s3_folder = s3_folder.rstrip('/')
                    # compress the output folder below
                    os.system(f"tar -czf {output_dir.rstrip('/')}.tar.gz -C {output_dir.rstrip('/')} .")
                    outtar = f"{output_dir.rstrip('/')}.tar.gz"
                    upload_file_to_s3(bucket_name, s3_folder, outtar)
                else:
                    print(f"Output directory not found, skipping upload: {output_dir}")

                if os.path.exists(mutation_file):
                    print(f"Uploading mutation file: {mutation_file}")
                    upload_file_to_s3(bucket_name, s3_folder, mutation_file)
                else:
                    print(f"Mutation file not found, skipping upload: {mutation_file}")

                if coverage_file and os.path.exists(coverage_file):
                    print(f"Uploading coverage file: {coverage_file}")
                    upload_file_to_s3(bucket_name, s3_folder, coverage_file)
                else:
                    print(f"Coverage file not found, skipping upload: {coverage_file}")

                if os.path.exists(averages_file):
                    print(f"Uploading averages file: {averages_file}")
                    upload_file_to_s3(bucket_name, s3_folder, averages_file)
                else:
                    print(f"Averages file not found, skipping upload: {averages_file}")

                if os.path.exists(bam_file):
                    print(f"Uploading BAM file: {bam_file}")
                    upload_file_to_s3(bucket_name, s3_folder, bam_file)
                else:
                    print(f"BAM file not found, skipping upload: {bam_file}")

                if os.path.exists(bai_file):
                    print(f"Uploading BAI file: {bai_file}")
                    upload_file_to_s3(bucket_name, s3_folder, bai_file)
                else:
                    print(f"BAI file not found, skipping upload: {bai_file}")

                contigsFile = os.path.join(output_dir, "data", "reference.fasta")
                # s3_path_contigs = f"s3://{bucket_name}/{s3_folder}"
                if os.path.exists(contigsFile):
                    print(f"Preparing and uploading reference files based on: {contigsFile}")
                    subprocess.run(["samtools", "faidx", contigsFile], check=True)
                    contigsIndex = contigsFile + ".fai"
                    upload_file_to_s3(bucket_name, s3_folder, contigsFile)
                    upload_file_to_s3(bucket_name, s3_folder, contigsIndex)
                else:
                    print(f"Contigs file not found, skipping upload: {contigsFile}")

            else:
                print(f"Output directory not found, skipping further processing for: {s3_folder}")

            # Cleanup: delete the local folder after processing (commented out for testing)
            # import shutil
            # shutil.rmtree(local_folder)

            # Generate presigned URLs for download links
            download_links = []
            for file_path in [outtar]:
                if os.path.exists(file_path):
                    key = os.path.join(s3_folder, os.path.basename(file_path))
                    url = generate_presigned_url(bucket_name, key, expiration=86400)
                    if url:
                        short_url = shorten_url(url)
                        download_links.append(f"{os.path.basename(file_path)}: {short_url}")

            if email and download_links:
                if app != "evolvingstem":
                    subject = f"Your breseq analysis results are ready!"
                    RETENTION_DAYS = "30"
                    body = (
                            "Dear colleague,\n\n"
                            "Your sequencing data has been analyzed and predicted mutations were identified. "
                            "You can access your results by downloading the files below.\n\n"
                            "For convenient browsing, your results will also be available on\n"
                            "https://midauthorbio.com/#breseq\n"
                            f"for {RETENTION_DAYS} days, after which they may be removed from the server.\n\n"
                            "The primary results file is located in the `/output` folder and is called "
                            "`index.html`. You should also review `summary.html` and `marginal.html`.\n\n"
                            "More instructions on interpreting breseq output are available here:\n"
                            "https://github.com/barricklab/breseq/wiki\n\n"
                            "Downloadable files:\n"
                            + "\n".join(download_links) +
                            "\n\n"
                    )
                else:
                    subject = f"Your breseq analysis results are ready!"
                    RETENTION_DAYS = "30"
                    body = (
                            "Dear colleague,\n\n"
                            "Your sequencing data has been analyzed and predicted mutations were identified. "
                            "You can access your results by downloading the files below.\n\n"
                            "For convenient browsing, your results will also be available on\n"
                            "https://evolvingstem.midauthorbio.com/\n"
                            f"for {RETENTION_DAYS} days, after which they may be removed from the server.\n\n"
                            "The primary results file is located in the `/output` folder and is called "
                            "`index.html`. You should also review `summary.html` and `marginal.html`.\n\n"
                            "More instructions on interpreting breseq output are available here:\n"
                            "https://github.com/barricklab/breseq/wiki\n\n"
                            "Downloadable files:\n"
                            + "\n".join(download_links) +
                            "\n\n"
                    )

                send_email_without_attachment(
                    sender_email="binfo@midauthorbio.com",
                    recipient_email=email,
                    subject=subject,
                    body=body
                )

            append_seen_folder(log_file_path, s3_folder)
            print(f"Completed processing for folder: {s3_folder}")
            return True

        except Exception as exc:
            usage.fail(str(exc))
            print(f"[FAILED] Unexpected error while processing {s3_folder}: {exc}")
            append_seen_folder(failed_log_file_path, s3_folder)
            print(f"[FAILED] Added to failed folders log: {s3_folder}")
            return False


if __name__ == "__main__":
    bucket_name = 'breseqappbucket'
    local_base_dir = '/home/ark/MAB/breseq/data'
    folders = list_folders_in_bucket(bucket_name)
    # user = list_user(bucket_name)
    base_output_dir = '/home/ark/MAB/breseq/results'
    app = "breseq"

    seen_folders = load_seen_folders(log_file_path)
    failed_folders = load_seen_folders(failed_log_file_path)

    new_folders = []

    for s3_folder in folders:
        if s3_folder in seen_folders:
            continue

        if s3_folder in failed_folders:
            print(f"[SKIP] Previously failed folder: {s3_folder}")
            continue

        existing_result_key = f"{s3_folder}output/index.html"

        if s3_key_exists(bucket_name, existing_result_key):
            print(f"[SKIP] Found existing S3 results for {s3_folder} at s3://{bucket_name}/{existing_result_key}")
            append_seen_folder(log_file_path, s3_folder)
            continue

        new_folders.append(s3_folder)

    # Debugging: Check if folders are retrieved
    print(f"Folders found in bucket: {folders}")
    if new_folders:
        for folder in new_folders:
            print(f"[NEW FOLDER] {folder}")
    else:
        print("[SCAN] No new folders found")

    if new_folders:
        print(
            f"[PARALLEL] Processing {len(new_folders)} folder(s) "
            f"with up to {MAX_PARALLEL_JOBS} concurrent job(s); "
            f"each breseq job uses {BRESEQ_THREADS_PER_JOB} thread(s)."
        )

        completed = 0
        failed = 0

        with ThreadPoolExecutor(max_workers=MAX_PARALLEL_JOBS) as executor:
            future_to_folder = {
                executor.submit(
                    process_s3_folder,
                    s3_folder,
                    bucket_name,
                    local_base_dir,
                    base_output_dir
                ): s3_folder
                for s3_folder in new_folders
            }

            for future in as_completed(future_to_folder):
                s3_folder = future_to_folder[future]
                try:
                    success = future.result()
                except Exception as exc:
                    print(f"[FAILED] Unhandled worker error for {s3_folder}: {exc}")
                    append_seen_folder(failed_log_file_path, s3_folder)
                    success = False

                if success:
                    completed += 1
                    print(f"[PARALLEL] Completed {s3_folder}")
                else:
                    failed += 1
                    print(f"[PARALLEL] Failed {s3_folder}")

        print(f"[PARALLEL] Completed {completed}; failed {failed}.")

    print("All folders processed.")
