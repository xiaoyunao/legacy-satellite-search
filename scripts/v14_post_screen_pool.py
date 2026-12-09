"""Run the same bounded measurements on previously unseen audit entries."""

from concurrent.futures import ProcessPoolExecutor
from scripts.v14_post_review import OUT, read
from scripts.v14_post_photometry import measure

if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        for num in pool.map(measure, read(OUT / "screen.private.json")):
            print(num, flush=True)
