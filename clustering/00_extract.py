import tarfile
import config as c

def extract(tar_file, extract_dir):
    with tarfile.open(tar_file, "r:gz") as tar:
        tar.extractall(path=extract_dir, filter="data")

if __name__ == "__main__":
    extract(c.TAR_FILE, c.EXTRACT_DIR)