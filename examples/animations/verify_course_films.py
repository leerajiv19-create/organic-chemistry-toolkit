"""Check the offline player's catalog and decode every local course movie."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json

import av

from course_films import CATALOG, FPS, H, OUT, W, _flow, _illustrated_path, _frames


def decode(entry):
    path = OUT / entry["file"]
    assert json.loads(path.with_suffix(".json").read_text("utf8")) == entry, path
    with av.open(str(path)) as movie:
        stream = movie.streams.video[0]
        stream.thread_count = 2
        times = []
        for frame in movie.decode(stream):
            assert not frame.is_corrupt and (frame.width, frame.height) == (W, H), path
            assert not times or times[-1] < frame.time <= times[-1]+1.001, path
            times.append(frame.time)
        assert len(times) == stream.frames and times[0] == 0, path
        assert abs(times[-1]-entry["duration"]) < .01, path
        assert len(entry["times"]) == len(entry["actions"]), path
        assert entry["times"][0] == 0 and entry["times"][-1] < times[-1], path
        for start, stop in zip(entry["times"], entry["times"][1:]+[times[-1]]):
            assert min(abs(t-start) for t in times) < .001, path
            # Long holds may be sparse; animation intervals must be present.
            ticks = [round(t*FPS) for t in times if start-.001 <= t < stop-.001]
            assert sum(b-a == 1 for a, b in zip(ticks, ticks[1:])) >= (46 if entry["arrows"] else 23), path
        return len(times), float(stream.duration*stream.time_base), path.stat().st_size


def main():
    if not __debug__:
        raise RuntimeError("Verification requires assertions.")
    page = (OUT/"index.html").read_text("utf8")
    entries, _ = json.JSONDecoder().raw_decode(page.split("const catalog=", 1)[1])
    files = {e["file"]: e for e in entries}
    assert len(files) == len(entries)
    assert set(files) == {p.name for p in OUT.glob("CHMB*.mp4")}
    counts = Counter()
    for course, units in CATALOG.items():
        for unit, rows in units.items():
            for pages, title, _, *inputs in rows:
                counts["lessons"] += 1
                serial = counts["lessons"]
                if inputs:
                    report = _flow(inputs)
                    selected = _illustrated_path(report, course, unit, pages)
                    paths = report["steps"].groupby("path")
                else:
                    selected = 1
                    paths = enumerate(_frames[course][unit][pages].split("|"), 1)
                for n, group in paths:
                    e = files.pop(f"{course}-{serial:03}-path-{n:02}.mp4")
                    assert (e["course"], e["unit"], e["title"], e["number"]) == (course, unit, title, serial)
                    assert e["selected"] == (n == selected)
                    if inputs:
                        assert e["actions"] == list(group.action) and e["guides"] == list(group.arrow_guide)
                        assert e["arrows"] == sum(map(len, group.transfers))
                        counts["paths"] += 1
                        counts["steps"] += len(group)
                        counts["arrows"] += e["arrows"]
                        counts["fishhooks"] += sum(len(s.transfers) for s in group.itertuples()
                                                   if s.electrons_per_arrow == 1)
                    else:
                        assert not e["arrows"] and len(e["actions"]) == len(group.split())-1
                        counts["overviews"] += 1
    assert not files
    with ThreadPoolExecutor(3) as pool:
        frames, seconds, sizes = zip(*pool.map(decode, entries))
    print(dict(counts))
    print(len(entries), "movies,", sum(frames), "frames,", round(sum(seconds), 2),
          "seconds,", round(sum(sizes)/1e6, 2), "MB")


if __name__ == "__main__":
    main()
