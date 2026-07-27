# Keeping Track

How to stay organized over 10 months without the organizing itself becoming the project.

---

## Two places, two jobs

| | Where | What it's for | How often |
|---|---|---|---|
| **The official record** | [`../SKILLS.md`](../SKILLS.md) in this repo | Skills, with links proving you learned them. Saved forever, part of what people will judge your work by. | When you finish a skill |
| **Day-to-day** | Notion | Task list, hours, reading queue, calendar. Nicer to look at, easy to update from your phone. | Weekly |

**Why both:** Notion is a better daily workspace, but it isn't part of what you show people and it doesn't keep a history. A professor will look at your GitHub, not your Notion.

**If you only do one, do the repo.** `SKILLS.md` with real links beats the prettiest dashboard.

---

## Setting up Notion

You already have Notion connected to Claude Code, but it didn't load in the session where these files were written. Run `/mcp` to check its status and reconnect it. Once it's working, just ask Claude to build the databases directly — you won't need the CSV files below.

### If you'd rather do it by hand

Two files are ready in [`../notion/`](../notion/):

- **`skills-tracker.csv`** — 50 skills with module, phase, hours, and why each one matters
- **`project-tasks.csv`** — 44 tasks with target dates

**To import:**

1. Make a new Notion page called **RNA Rule of 5**
2. Type `/database` and pick **Table view**
3. Click the `⋯` menu at the top right, then **Merge with CSV**
4. Pick the file
5. Notion will guess the column types. Fix three by hand: **Status** should be a *Select*, the date columns should be *Date*, and **Hours** should be a *Number*.

### Views worth setting up

**For skills:**
- Grouped by Phase — gives you Summer / Fall / Winter / Spring columns
- Grouped by Category — shows the shape of what you're learning, useful when someone asks what you're actually good at
- Filtered to "in progress" — just what you're doing now

**For tasks:**
- Calendar view — makes the timeline feel real
- Filtered to the next 14 days — your weekly planning view

**Worth five minutes:** add a Relation property linking tasks to skills. Then each task shows which skills it builds, and each skill shows the work that proves it.

---

## Fifteen minutes a week

That's the whole system.

1. **Write in the learning log** at the bottom of `SKILLS.md` — a sentence or two on what you did and what broke.
2. **Tick off any finished skill**, with a link. No link, no tick.
3. **Update the progress table** at the top.
4. **Look at the next two weeks** and pick your next three tasks.
5. **Save and push your work.** Your commit history becomes proof of steady effort, which counts for something on its own.

The learning log matters more than it looks. Eight months from now, when you're writing your methods section or a professor asks you to walk them through the project, that log is the difference between reconstructing from memory and just reading it off the page.

---

## Finish something every month

The milestones in [`01-project-plan.md`](01-project-plan.md) are about six weeks apart, and each one produces something you can point at.

Long solo projects usually die from feeling invisible, not from being too hard. So:

- Push your work weekly, even small changes
- Add a line to the README when you finish a step
- Show a figure to someone — a friend, a group chat, anyone
- Explain what you found out loud. That's how you discover whether you actually understand it.

---

## One warning

At some point you'll be tempted to reorganize all of this. A different app, a better template, a custom dashboard.

**That's procrastination dressed up as productivity.** The system above is deliberately minimal because the project is the point. If you catch yourself redesigning the tracker, go read a paper instead.
