"""Show why a job failed on the summary page of its GitHub Actions run, which can be read without opening the log."""

import os
import re


def shortened(text, limit):
    return text if len(text) <= limit else text[:limit // 4] + "\n...\n" + text[len(text) - (limit - limit // 4):]


def failure_texts(message, limit=6000):
    """What every failed test printed if this is the output of CTest, or else what sounds like an error, and the end."""
    text = str(message)
    failed = re.findall(r"^ *\d+/\d+ Test +#\d+: \S+ [ .]*\*\*\*.*?(?=^ +Start +\d+: |^ *\d+/\d+ Test +#|^\d+% tests passed|\Z)",
                        text, re.M | re.S)
    if failed:
        return [shortened(test.strip(), limit) for test in failed[:9]]  # GitHub shows ten per step
    lines = text.splitlines()
    telling = [line for line in lines if re.search(r"error|fail|undefined|unresolved|Traceback", line, re.I)][:40]
    return ["\n".join(telling)[:limit // 2] + "\n...\n" + "\n".join(lines)[-limit // 2:]]


def announce_failure(message):
    if os.environ.get("GITHUB_ACTIONS") != "true":
        return
    for text in failure_texts(message):
        print("::error title=Failure::" + text.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A"), flush=True)
