# Agent skill for geochem

[`geochem/`](geochem/) is an [Agent Skill](https://agentskills.io/specification) that teaches an AI
assistant to use the Python package [geochem](https://github.com/volcanlab/geochem): which diagram to
use, which columns it needs, and how to customize it. The skill is written for geochem 0.9.1.6.
Water diagrams are available from 0.9.0, but 0.9.0 has different rules for negative and infinite
concentrations and does not support Na-K-Mg isotherms. See the [version notes](geochem/SKILL.md#1-install-and-check-the-version).
To update, run `python -m pip install --upgrade geochem`. Install the Python package from
[PyPI](https://pypi.org/project/geochem/) and get
the skill separately from GitHub: `pip install geochem` does **not** include the skill.

```text
geochem/
  SKILL.md        Main instructions
  references/     Details of each diagram, options, and recipes
  scripts/        check_data.py: reports which diagrams a data file supports (read-only)
```

## Ask a local assistant to install both

Open Claude Code, OpenAI Codex CLI, Gemini CLI, or another tool that can run commands and write files
**on your computer**. Start it in the project where you want to use `geochem`. A cloud coding agent can
only install into the environment it can access; check where it is running before approving writes.
For account requirements, see [Claude Code](https://code.claude.com/docs/en/quickstart),
[Codex](https://help.openai.com/en/articles/11369540-using-codex-with-your-chatgpt-plan), and
[Gemini CLI](https://geminicli.com/plans/).

Copy and paste this prompt:

```text
Install the geochem Python package and its Agent Skill for this project.
First confirm that you can run commands on my computer. Identify the project root,
its Python environment, and your documented project skill directory. Tell me the
actual paths. Do not guess; ask if you cannot determine them or need permissions.

Install the released package from https://pypi.org/project/geochem/ using
`python -m pip install geochem` in the project's virtual environment, or
`uv add geochem` if this is a uv project. If no environment exists, propose one;
do not install globally or replace an existing installation without asking.
If I ask for the GitHub source instead of PyPI, use the installation instructions
in the official repository's README.

Get the complete `skills/geochem` folder from the `main` branch of the official
repository, https://github.com/volcanlab/geochem. Copy it into your documented
project skill directory as `geochem/`, keeping SKILL.md, references/ and scripts/.
If the target already exists, stop and ask before replacing or merging anything.

In the same Python environment, import geochem and report its version and file
path. Verify that the copied geochem/SKILL.md is present. Report the exact
paths, commands and results. If you cannot run the commands or reach either
source, say what was not done and give me manual steps instead.
```

For use across projects, ask for the **user** skill location instead. The assistant still needs
`geochem` in the Python environment it uses to run your code.

## Install manually

### Get the skill

From a directory that does not already contain a `geochem` checkout:

```bash
git clone --branch main --depth 1 https://github.com/volcanlab/geochem.git
cd geochem
```

Without Git, use **Code > Download ZIP** on [the official repository](https://github.com/volcanlab/geochem)
with `main` selected. Unzip it and open the extracted directory. Use `skills/geochem`, not the whole repository.

### Copy the folder to your assistant

| Local assistant and official instructions | For all your projects | For one project (relative to its root) |
|---|---|---|
| [Claude Code](https://code.claude.com/docs/en/skills) | `~/.claude/skills/geochem/` | `.claude/skills/geochem/` |
| [OpenAI Codex CLI](https://learn.chatgpt.com/docs/build-skills) | `~/.agents/skills/geochem/` | `.agents/skills/geochem/` |
| [Gemini CLI](https://geminicli.com/docs/cli/skills/) | `~/.gemini/skills/geochem/` or `~/.agents/skills/geochem/` | `.gemini/skills/geochem/` or `.agents/skills/geochem/` |

One copy in `~/.agents/skills/` can serve both Codex CLI and Gemini CLI. For another assistant,
use its own documented location. On macOS or Linux, from the downloaded repository directory:

```bash
skill_dir="$HOME/.agents/skills"  # Codex CLI and Gemini CLI
# For Claude Code, use: skill_dir="$HOME/.claude/skills"
# For project scope, use the actual absolute path to that project's skill directory.
if [ -e "$skill_dir/geochem" ] || [ -L "$skill_dir/geochem" ]; then
    printf 'Already exists: %s\n' "$skill_dir/geochem"
else
    mkdir -p "$skill_dir" &&
        cp -R skills/geochem "$skill_dir/geochem" &&
        test -f "$skill_dir/geochem/SKILL.md" &&
        printf 'Verified: %s\n' "$skill_dir/geochem/SKILL.md"
fi
```

On Windows, use File Explorer to create the chosen skills directory under your user profile or
project. If it does not already contain `geochem`, copy the entire `skills/geochem` folder into it.
Verify that `geochem/SKILL.md` is present. On any platform, open a new assistant session to try the skill.

### Install and verify the Python package

Run these commands in your project's activated Python virtual environment, not in the downloaded
source tree (which can shadow the installed package):

```bash
python -m pip install geochem
python -c "import geochem; print(geochem.__version__, geochem.__file__)"
```

Or, from your existing [uv project](https://docs.astral.sh/uv/concepts/projects/dependencies/):

```bash
uv add geochem
uv run python -c "import geochem; print(geochem.__version__, geochem.__file__)"
```

For a direct install from the official GitHub source rather than PyPI, see the
[main README](https://github.com/volcanlab/geochem/blob/main/README.md#installation).

## Use the skill in a web chat

A regular web chat does **not** install the skill or package on your computer. Uploading a skill
adds instructions to the provider's service; it does not install any Python packages. Uploads,
execution and network access depend on the product and account.

- **ChatGPT:** [Skills in ChatGPT](https://help.openai.com/en/articles/20001066-skills-in-chatgpt)
  documents skill uploads for eligible Business, Enterprise, Healthcare and Edu workspaces,
  subject to workspace settings. If enabled, go to **Plugins > Skills > Add > Upload from your
  computer**, then follow the upload dialog. If Skills is unavailable, use [file attachments](https://help.openai.com/en/articles/8555545-uploading-files-audio-and-videos-to-chatgpt)
  where supported, or paste the instructions. [Data Analysis](https://help.openai.com/en/articles/8437071-data-analysis-with-chatgpt)
  can run Python in its own environment, but that environment cannot make external requests, so
  do not expect it to fetch `geochem` from PyPI or GitHub.
- **Claude (claude.ai):** [Upload a custom skill](https://support.claude.com/en/articles/12512180-use-skills-in-claude)
  as a ZIP containing the top-level `geochem/` folder, following [Anthropic's ZIP format](https://support.claude.com/en/articles/12512198-how-to-create-custom-skills).
  Skills are available on Free, Pro, Max, Ultra, Team and Enterprise when code execution is enabled
  and organization policy permits it. Python runs in [Claude's sandbox](https://support.claude.com/en/articles/12111783-create-and-edit-files-with-claude);
  installing from PyPI there requires package-manager network access, which can be restricted.
  On macOS or Linux, from the downloaded repository, create the ZIP with:

  ```bash
  (cd skills && zip -r ../geochem-skill.zip geochem)
  ```

- **Gemini (web):** [Gemini Apps Skills](https://support.google.com/gemini/answer/17094296?hl=en)
  documents **Customize > Skills > Create > Upload** for signed-in users aged 18 or older. Select
  the `skills/geochem` folder or a ZIP with `SKILL.md` in its main folder. Skill scripts cannot
  access the internet. Separately, when [Gemini Tasks](https://support.google.com/gemini/answer/17094507?hl=en)
  is available to your account, its [remote computer](https://support.google.com/gemini/answer/18789153?hl=en)
  can run code and install packages if network access is available and you turn it on (off by
  default). If Skills is unavailable, use [file attachments](https://support.google.com/gemini/answer/14903178?hl=en).

If you cannot upload a skill, attach `SKILL.md` and the relevant file from `references/` (for
example, `spider.md`) if supported, or paste their contents. Try this prompt:

```text
Follow the geochem SKILL.md and references I provided. Tell me whether you are
using them as chat context or as an installed web skill. Do not try to install
anything on my computer. If you can run Python, check whether geochem imports
and report its version. Only if your remote environment permits package downloads,
try installing geochem from PyPI there and check the import again. If you cannot
run it, give me the Python code and the commands to run it in my own environment.
Do not claim that an installation or an import succeeded unless you ran the check.
```

## Try it or update it

Ask in your language, for example:

- "Use the geochem skill to plot a TAS diagram of `samples.csv`, with a color for each volcano."
- "Which tectonic diagrams can I make with this table?"
- "Plot these hot springs on Piper and Na-K-Mg diagrams, and check the charge balance."
- "Make a figure for a paper with TAS, AFM, and a REE diagram."

Check the figures and the messages of the functions: the assistant can make mistakes.
For a manual update, download the new skill, move your existing `geochem/` folder to a backup
outside the skills directory, then repeat the copy step. This keeps old and new files from
mixing. Check that the release of the Python package matches the skill you are using.

## License

MIT, as the code of geochem. The examples use synthetic data. Errors and suggestions:
<https://github.com/volcanlab/geochem/issues>.
