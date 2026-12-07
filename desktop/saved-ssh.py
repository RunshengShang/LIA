"""Adapt the current Windows user's existing DPAPI-backed SSH profile."""

import importlib.util
import json
import os
import posixpath
import stat
import sys
import threading
from pathlib import Path


def ssh(client, command):
    channel = client.get_transport().open_session(timeout=25)
    channel.exec_command(command)

    def forward_eof():
        os.read(sys.stdin.fileno(), 1)
        try:
            channel.shutdown_write()
        except OSError:
            pass

    threading.Thread(target=forward_eof, daemon=True).start()
    try:
        while True:
            active = False
            for ready, read, output in [
                (channel.recv_ready, channel.recv, sys.stdout.buffer),
                (channel.recv_stderr_ready, channel.recv_stderr, sys.stderr.buffer),
            ]:
                if ready():
                    output.write(read(65536))
                    output.flush()
                    active = True
            if not active:
                if channel.exit_status_ready():
                    return channel.recv_exit_status()
                threading.Event().wait(0.03)
    finally:
        channel.close()


def get_directory(sftp, remote, local):
    os.mkdir(local)
    for item in sftp.listdir_attr(remote):
        name = item.filename
        if name in (".", "..") or "/" in name or "\\" in name:
            raise ValueError("Invalid remote file name")
        src, dst = posixpath.join(remote, name), os.path.join(local, name)
        if stat.S_ISDIR(item.st_mode):
            get_directory(sftp, src, dst)
        elif stat.S_ISREG(item.st_mode):
            sftp.get(src, dst)


def main():
    request = json.loads(sys.stdin.buffer.readline())
    helper = Path(sys.argv[1]) / "server_access.py"
    spec = importlib.util.spec_from_file_location("lia_saved_ssh", helper)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    client, _ = module.connect()
    try:
        action = request["action"]
        if action == "ssh":
            return ssh(client, request["command"])
        with client.open_sftp() as sftp:
            if action == "check":
                sftp.stat(request["remote"])
            elif action == "put":
                sftp.put(request["local"], request["remote"])
            elif action == "get":
                sftp.get(request["remote"], request["local"])
            elif action == "getDirectory":
                get_directory(sftp, request["remote"], request["local"])
            else:
                raise ValueError("Unknown SFTP action")
        return 0
    finally:
        client.close()


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as error:
        print(str(error), file=sys.stderr)
        sys.exit(1)
