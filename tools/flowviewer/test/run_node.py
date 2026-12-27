#!/usr/bin/env python3
"""Run a script with Node.js, or skip the test where that Node.js is absent.

    run_node.py NODE SCRIPT [ARG...]

CMake stores the path NODE when the build is configured. Another host that runs the tests from the same build
directory, such as another node of a cluster, may not have it. The exit status is then 77, which CTest reports as
skipped. Otherwise the exit status is that of the script.
"""

import shutil
import subprocess
import sys

node = shutil.which(sys.argv[1])
if node is None:
    print("Node.js (%s) is not available on this host: skipped" % sys.argv[1])
    sys.exit(77)
sys.exit(subprocess.run([node] + sys.argv[2:]).returncode)
