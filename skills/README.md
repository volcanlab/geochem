# Agent skill for geochem

[`geochem/`](geochem/) is a skill that teaches an AI assistant to use the Python package
[geochem](https://github.com/volcanlab/geochem): which diagram to use, the columns that it needs, and how
to customize the figures, without reading the source code. It follows the open
[Agent Skills](https://agentskills.io/specification) format, so the same folder works with different
assistants. It is written for geochem 0.8.2. With an older version, update the package
(`python -m pip install --upgrade geochem`): 0.8.2 corrects wrong results of `geochem.coda`.

```text
geochem/
  SKILL.md        Main instructions
  references/     Details of each diagram, options, and recipes
  scripts/        check_data.py: which diagrams a data file allows (it only reads the file)
```

## 1. Get the folder

Clone the repository:

```bash
git clone https://github.com/volcanlab/geochem.git
cd geochem
```

Or without Git: on <https://github.com/volcanlab/geochem>, choose **Code > Download ZIP**, unzip it, and open a
terminal in the unzipped folder. The skill is in `skills/geochem`. `pip install geochem` does **not**
include it.

## 2. Copy it to your assistant

Copy the complete folder, and keep its name, `geochem`:

| Assistant | For all your projects | For one project |
|---|---|---|
| Claude Code | `~/.claude/skills/geochem/` | `.claude/skills/geochem/` |
| Codex | `~/.agents/skills/geochem/` | `.agents/skills/geochem/` |
| Gemini CLI | `~/.gemini/skills/geochem/` or `~/.agents/skills/geochem/` | `.gemini/skills/geochem/` or `.agents/skills/geochem/` |

One copy in `~/.agents/skills` is enough for Codex and Gemini CLI. On macOS or Linux, from the folder of
the repository:

```bash
# Claude Code
mkdir -p ~/.claude/skills
cp -R skills/geochem ~/.claude/skills/

# Codex and Gemini CLI
mkdir -p ~/.agents/skills
cp -R skills/geochem ~/.agents/skills/
```

On Windows (PowerShell), for Claude Code; use `.agents` instead of `.claude` for the others:

```powershell
New-Item -ItemType Directory -Force "$HOME\.claude\skills"
Copy-Item -Recurse skills\geochem "$HOME\.claude\skills\"
```

Start a new session after copying it. The assistant also needs Python with the package:
`python -m pip install geochem`.

Locations, according to the documentation of [Claude Code](https://code.claude.com/docs/en/skills),
[Codex](https://developers.openai.com/codex/skills), and
[Gemini CLI](https://geminicli.com/docs/cli/skills/). Other assistants that support Agent Skills have their own
folder: see their documentation.

## 3. Use it

Ask in your language, for example:

- "Plot a TAS diagram of `samples.csv`, with a color for each volcano."
- "Which tectonic diagrams can I make with this table?"
- "Make a figure for a paper with TAS, AFM, and a REE diagram."

The assistant loads the skill when the request is about geochemical diagrams. You can also ask for it: "use
the geochem skill". Check the figures and the messages of the functions: the assistant can make mistakes.

### Assistants without skills

Attach `SKILL.md` to the conversation or to the files of your project, and add the file of `references/` that you
need (for example, `spider.md`). Then write: "Follow SKILL.md to use geochem". If the assistant cannot run Python,
ask for the code and run it yourself.

## 4. Update it

Get the new version, move the old copy to a backup outside the folder of the skills, and copy the folder
again. In this way no old files are mixed with the new ones, and nothing is lost:

```bash
git pull                                  # or download the ZIP again
mv ~/.claude/skills/geochem ~/geochem-skill-backup-$(date +%Y%m%d-%H%M%S)
cp -R skills/geochem ~/.claude/skills/
```

On Windows (PowerShell):

```powershell
Move-Item "$HOME\.claude\skills\geochem" "$HOME\geochem-skill-backup-$(Get-Date -Format yyyyMMdd-HHmmss)"
Copy-Item -Recurse skills\geochem "$HOME\.claude\skills\"
```

Do the same in `~/.agents/skills` if you use it. If you edited your copy, your changes are in the backup. Delete
the backup when you do not need it. Update the package too: `python -m pip install --upgrade geochem`.

## License

MIT, as the code of geochem. The examples use synthetic data. Errors and suggestions:
<https://github.com/volcanlab/geochem/issues>.
