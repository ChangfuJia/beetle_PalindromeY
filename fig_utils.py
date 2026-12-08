"""Figure helper: strip_notes(fig) removes the figure title, explanatory notes, long axes titles and long in-plot notes before a figure is saved.
Axis labels, tick labels, legends, colour bars and short labels (panel letters, region or chromosome names, n, P values) are kept."""
MAXLEN = 24

def _long(s):
    s = (s or "").strip()
    return len(s) > MAXLEN or ("\n" in s and len(s) > 12)

def strip_notes(fig):
    if getattr(fig, "_suptitle", None) is not None: fig._suptitle.set_text("")
    for t in list(fig.texts):
        if _long(t.get_text()): t.remove()
    for ax in fig.axes:
        for loc in ("left", "center", "right"):
            s = ax.get_title(loc)
            if s and _long(s):
                head = s.split(": ")[0].split("\n")[0].strip()
                ax.set_title(head if (": " in s and 0 < len(head) <= MAXLEN) else "", loc=loc)
        for t in list(ax.texts):
            if _long(t.get_text()): t.remove()
    return fig
