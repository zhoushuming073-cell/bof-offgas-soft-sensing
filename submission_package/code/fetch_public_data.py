"""Optional public dataset downloader with pinned SHA-256 verification.

Downloads the eight publicly hosted files used to reconstruct the four environmental
and laboratory sensor archives (~522 MiB total). Does not overwrite existing files
and does not download unless --download is explicitly passed.
"""

from argparse import ArgumentParser
from hashlib import file_digest, sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen

SHA256_PINS = {
    "air.zip": "d4a64013fb385288a8a48d9d193ca7079b2e1bbddf6f8d458feb8c08ab2b8a2a",
    "mox.zip": "cb5ce4a6af1a51b933d1979952d7845f0e9baac54e15a81a1e3599e8b85905d4",
    "ASE4.csv": "76d1fc176f0709f922846805b6a9d89184856fff4a1008e0d432ec605d07ea3a",
    "ASE12.csv": "2b10da0b2c66707afc1378cd0c149923730ffc7da49a6f3ff3be348a48114767",
    "node_3.csv": "70be1ec7140f3cd2c539214a4e4b8dfdf81751a9636e16cf5f6988fc44ce4d3f",
    "node_5.csv": "86e8e0e94432f532e39aa10e5d69b99374016a64009e54d3d2ccd0760b00984f",
    "node_TH2_MER.csv": "17206f9952d9006bca1ee8c8623e3def9fd768bd94d503ddaebf781eb2c59c27",
    "node_TH7_KEMP.csv": "9519a5287f9cb420c2c07ff7987c0d464c4ddad474cddc9193b5d2c68c779754",
}

_LONDON = (
    "https://media.githubusercontent.com/media/AndresMercad0/"
    "qm-airquality-network-data/2efb7b335ee3266cc724772b8c8b04e3ff361bbe/data/"
)
_ROUEN = "https://data.mendeley.com/public-files/datasets/82dnstrd93/files/"

SOURCE_URLS = {
    "air.zip": "https://archive.ics.uci.edu/static/public/360/air+quality.zip",
    "mox.zip": "https://archive.ics.uci.edu/static/public/487/gas+sensor+array+temperature+modulation.zip",
    "ASE4.csv": _ROUEN + "baa43a8a-4593-4c41-a5fb-7b529afd479a/file_downloaded",
    "ASE12.csv": _ROUEN + "44f1e090-71ec-4164-9259-a57758eddd30/file_downloaded",
    "node_3.csv": _LONDON + "node_3.csv",
    "node_5.csv": _LONDON + "node_5.csv",
    "node_TH2_MER.csv": _LONDON + "reference/node_TH2_MER.csv",
    "node_TH7_KEMP.csv": _LONDON + "reference/node_TH7_KEMP.csv",
}


def fetch_all(target_dir: Path):
    target_dir.mkdir(parents=True, exist_ok=True)
    for fname, url in SOURCE_URLS.items():
        dest = target_dir / fname
        if dest.is_symlink():
            raise RuntimeError(f"Refusing symlink target: {fname}")
        if dest.exists():
            with dest.open("rb") as f:
                if file_digest(f, "sha256").hexdigest() != SHA256_PINS[fname]:
                    raise RuntimeError(f"Checksum mismatch for existing file: {fname}")
            print(f"Verified existing file: {fname}", flush=True)
            continue
        print(f"Downloading {fname}...", flush=True)
        digest = sha256()
        tmp = None
        try:
            with NamedTemporaryFile(dir=target_dir, delete=False) as f:
                tmp = Path(f.name)
                req = Request(url, headers={"User-Agent": "FinitePanelCalibrationRepro/1.0"})
                with urlopen(req, timeout=240) as stream:
                    if not stream.geturl().startswith("https://"):
                        raise RuntimeError("Non-HTTPS redirect rejected")
                    total = 0
                    while chunk := stream.read(1024 * 1024):
                        total += len(chunk)
                        if total > 250 * 1024 * 1024:
                            raise RuntimeError(f"Unexpected payload size for {fname}")
                        digest.update(chunk)
                        f.write(chunk)
            if digest.hexdigest() != SHA256_PINS[fname]:
                raise RuntimeError(f"SHA-256 mismatch after download: {fname}")
            dest.hardlink_to(tmp)
            print(f"Verified {fname} ({total:,} bytes)", flush=True)
        finally:
            if tmp is not None:
                tmp.unlink(missing_ok=True)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path, help="Destination directory for public raw files")
    ap.add_argument("--download", action="store_true", help="Perform download after reviewing source licenses")
    args = ap.parse_args()
    if not args.download:
        for name, url in SOURCE_URLS.items():
            print(f"{name}\t{SHA256_PINS[name]}\t{url}")
    else:
        fetch_all(args.directory)
