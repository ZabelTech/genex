# Claude skills

## genoscope

`genoscope/` is a Claude skill that teaches Claude to use the genoscope MCP server well:
how to turn the tools' results about one person's genome into insights that are
interesting, entertaining and scientifically honest. It complements the server's own
instructions and tool descriptions with first moves, tour recipes (`recipes.md`), a
storytelling pattern, wording for evidence strength and handling of sensitive topics.
Claude loads it when a user who has the server connected asks about their genome.

### Install

- **Claude Code:** copy or symlink the `genoscope` directory into `~/.claude/skills/`:

  ```
  ln -s "$PWD/skills/genoscope" ~/.claude/skills/genoscope
  ```

- **Claude apps that support custom skills:** zip the `genoscope` directory and upload it
  as a skill in the app's skill settings.

The skill only helps when the genoscope MCP server is connected; it adds no tools itself.
