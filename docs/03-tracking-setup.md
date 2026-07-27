# Tracking Setup

How to track skills and tasks across a 10-month project without the tracking itself becoming the project.

---

## The two-layer approach

| Layer | Lives in | Purpose | Updated |
|---|---|---|---|
| **Source of truth** | [`../SKILLS.md`](../SKILLS.md) in this repo | Skills with evidence links. Version-controlled, survives everything, is part of your credential. | When you finish a skill |
| **Working surface** | Notion | Daily task board, hours logged, reading queue, calendar view. Nice to look at, easy to update from your phone. | Daily/weekly |

**Why both:** Notion is a better daily interface, but it isn't part of your portfolio and it isn't version-controlled. A PI will look at your GitHub repo, not your Notion. So the repo holds the record; Notion holds the workflow.

**If you only do one, do the repo.** `SKILLS.md` with real evidence links is worth more than the prettiest Notion dashboard.

---

## Notion MCP — current status

⚠️ **The Notion MCP server was not connected in the Claude Code session that generated this repo.** If you had it configured, it wasn't active here.

To connect it:

```bash
claude mcp add --transport http notion https://mcp.notion.com/mcp
```

Then run `/mcp` inside Claude Code to complete the OAuth flow in your browser. Once connected, ask Claude to create and populate the databases directly — no CSV import needed.

Check what's connected at any time with:

```bash
claude mcp list
```

---

## Manual import (works right now, no MCP required)

Two CSV files are ready in [`../notion/`](../notion/):

- **`skills-tracker.csv`** — 50 skills with module, phase, category, hours, and a "Why It Matters" column
- **`project-tasks.csv`** — 44 tasks mapped to work packages with target dates

### To import

1. In Notion, create a new page called **RNA Rule of 5**
2. Type `/database` → **Table view** → **New database**
3. Click the `⋯` menu at the top right → **Merge with CSV**
4. Select the CSV file
5. Notion will infer column types — fix these three by hand:
   - **Status** → change to a *Select* property (Not started / In progress / Done)
   - **Date Completed** / **Target Date** → change to a *Date* property
   - **Hours** → change to a *Number* property

### Recommended views once imported

**Skills database:**
- **Board grouped by Phase** — your default. Shows Summer/Fall/Winter/Spring columns.
- **Board grouped by Category** — shows the shape of what you're learning (Programming / Cheminformatics / Statistics / ML / Communication). Useful when someone asks "what are you actually good at?"
- **Table filtered to Status = In progress** — what you're working on right now, nothing else.

**Tasks database:**
- **Calendar by Target Date** — makes the 10-month timeline feel real
- **Board grouped by Work Package** — mirrors the project plan
- **Table filtered to Target Date within the next 14 days** — your weekly planning view

### Linking the two

Add a **Relation** property on the Tasks database pointing at Skills. Then each task shows which skills it exercises, and each skill shows the tasks that produced its evidence. This takes about five minutes and is the single most useful bit of Notion structure here.

---

## Weekly rhythm

Fifteen minutes, once a week. That's the whole system.

1. **Log hours** in the learning log at the bottom of `SKILLS.md` — one or two sentences on what you did and what broke.
2. **Move any completed skill** to ✅ in `SKILLS.md` *with an evidence link*. No link, no checkmark.
3. **Update the progress table** at the top of `SKILLS.md`.
4. **Look at the next 14 days** in the Notion calendar view and pick the next three tasks.
5. **Commit and push.** The commit history becomes a record of consistent work, which is itself evidence.

The learning log matters more than it looks. When you write the methods section eight months from now — or when a PI says *"walk me through what you did"* — that log is the difference between reconstructing from memory and reading it off the page.

---

## Ship something every month

The milestones in [`01-project-plan.md`](01-project-plan.md) are spaced roughly six weeks apart, and each produces a visible artifact. Long solo projects die from invisibility, not difficulty. Some ways to stay visible:

- Push commits weekly, even small ones
- Write a short README section when a work package completes
- Post a figure to a lab Slack, a group chat, or your own notes
- Tell someone what you found — explaining it out loud is how you find out whether you understand it

---

## A note on tool churn

You will be tempted to reorganize the tracking system. Obsidian, Linear, a custom dashboard, a different Notion template. **This is procrastination wearing a productivity costume.** The system above is deliberately minimal because the project is the point. If you catch yourself redesigning the tracker, go read a paper instead.
