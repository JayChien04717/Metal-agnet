"""Print the AEDT message window (errors / warnings) of an open AEDT project.

Usage:
    python code/aedt/aedt_messages.py [--project NAME] [--design NAME] [--limit 40]
    python code/aedt/aedt_messages.py [design]     # uses the active AEDT project
"""
from argparse import ArgumentParser
from pathlib import Path as _ProjectPath
import sys as _project_sys

_project_root = _ProjectPath(__file__).resolve().parents[2]
_project_sys.path.insert(0, str(_project_root / 'code' / 'general'))
from project_paths import configure as _configure  # noqa: E402

_configure(__file__)
from pyEPR.ansys import HfssApp  # noqa: E402


def main():
    ap = ArgumentParser(description='Print recent messages from the open Ansys AEDT message window.')
    ap.add_argument('design_pos', nargs='?', default='', help='Optional design name (positional shortcut)')
    ap.add_argument('--project', default=None, help='Project name (default: active AEDT project)')
    ap.add_argument('--design', default=None, help='Design name (default: project-level messages)')
    ap.add_argument('--limit', type=int, default=40, help='Number of trailing messages to print (default: 40)')
    args = ap.parse_args()

    desk = HfssApp().get_app_desktop()._desktop
    project = args.project
    if not project:
        active = desk.GetActiveProject()
        if active is None:
            raise SystemExit('No active AEDT project; pass --project <name>.')
        project = active.GetName()
    design = args.design if args.design is not None else args.design_pos
    messages = desk.GetMessages(project, design, 0)
    for m in messages[-args.limit:]:
        print(m)


if __name__ == '__main__':
    main()
