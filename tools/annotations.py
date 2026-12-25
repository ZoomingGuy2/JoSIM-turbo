"""Show why a job failed on the summary page of its GitHub Actions run, which can be read without opening the log."""

import os
import re


def announce_failure(message, limit=6000):
    if os.environ.get("GITHUB_ACTIONS") != "true":
        return
    lines = str(message).splitlines()
    telling = [line for line in lines if re.search(r"error|fail|undefined|unresolved|Traceback", line, re.I)][:40]
    text = "\n".join(telling)[:limit // 2] + "\n...\n" + "\n".join(lines)[-limit // 2:]
    print("::error title=Failure::" + text.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A"), flush=True)
