
"""
Download the exact Wind CDF files used in the study.

Run from the project directory:

    python scripts/download_data.py
"""

import hashlib
import requests
import pandas as pd

from pathlib import Path


def sha256(path):

    digest = hashlib.sha256()

    with path.open("rb") as file:

        for chunk in iter(
            lambda: file.read(1024 * 1024),
            b""
        ):

            digest.update(chunk)

    return digest.hexdigest()


def main():

    manifest = pd.read_csv(
        "results/data_manifest.csv"
    )

    for _, row in manifest.iterrows():

        path = Path(row["Local_path"])

        path.parent.mkdir(
            parents=True,
            exist_ok=True
        )

        expected = row["SHA256"]

        # Skip files that already exist
        # and match the original checksum

        if path.exists():

            if sha256(path) == expected:

                print("Verified:", path.name)

                continue

            raise RuntimeError(
                f"Existing file checksum mismatch: {path}"
            )

        print("Downloading:", path.name)

        temp = path.with_suffix(".cdf.part")

        try:

            with requests.get(
                row["Download_URL"],
                stream=True,
                timeout=(30, 180)
            ) as response:

                response.raise_for_status()

                with temp.open("wb") as file:

                    for chunk in response.iter_content(
                        chunk_size=1024 * 1024
                    ):

                        file.write(chunk)

            if sha256(temp) != expected:

                raise RuntimeError(
                    f"Checksum mismatch: {path.name}"
                )

            temp.replace(path)

            print("Downloaded and verified:", path.name)

        finally:

            if temp.exists():

                temp.unlink()

    print()
    print("ALL REQUIRED DATA FILES VERIFIED")


if __name__ == "__main__":

    main()
