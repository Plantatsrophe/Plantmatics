import type { ReactNode } from "react";

interface BotanicalMarkdownViewProps {
  markdown: string;
  testId?: string;
}

function renderInlineFormatted(text: string): ReactNode[] {
  const parts: ReactNode[] = [];
  const tokenRe = /(\*\*[^*]+\*\*|\*[^*]+\*|_[^_]+_|`[^`]+`)/g;
  let last = 0;
  let match: RegExpExecArray | null;
  let k = 0;
  while ((match = tokenRe.exec(text)) !== null) {
    if (match.index > last) {
      parts.push(text.slice(last, match.index));
    }
    const tok = match[0];
    if (tok.startsWith("**") && tok.endsWith("**")) {
      parts.push(<strong key={k++}>{tok.slice(2, -2)}</strong>);
    } else if ((tok.startsWith("*") && tok.endsWith("*")) || (tok.startsWith("_") && tok.endsWith("_"))) {
      parts.push(<em key={k++}>{tok.slice(1, -1)}</em>);
    } else if (tok.startsWith("`") && tok.endsWith("`")) {
      parts.push(
        <code key={k++} style={{ fontFamily: "var(--font-mono)", fontSize: "0.88em", padding: "1px 4px", borderRadius: 4, background: "rgba(27,32,37,0.08)" }}>
          {tok.slice(1, -1)}
        </code>,
      );
    } else {
      parts.push(tok);
    }
    last = tokenRe.lastIndex;
  }
  if (last < text.length) parts.push(text.slice(last));
  return parts;
}

export function BotanicalMarkdownView({ markdown, testId }: BotanicalMarkdownViewProps) {
  const normalized = (markdown || "").replace(/\r\n/g, "\n");
  const lines = normalized.split("\n");

  return (
    <div
      data-testid={testId}
      className="reading-sheet-prose"
      style={{ fontFamily: "var(--font-serif)", fontSize: 15, lineHeight: 1.68, display: "grid", gap: 6 }}
    >
      {lines.map((rawLine, idx) => {
        const emspCount = (rawLine.match(/&emsp;|&#8195;|\u2003/g) || []).length;
        const clean = rawLine.replace(/&emsp;|&#8195;|\u2003/g, "").replace(/&nbsp;/g, " ").trim();
        if (!clean) return <div key={idx} style={{ height: 4 }} aria-hidden="true" />;

        if (clean.startsWith("### ")) {
          return (
            <h4 key={idx} style={{ margin: "10px 0 2px", fontSize: 15.5, fontWeight: 700 }}>
              {renderInlineFormatted(clean.slice(4))}
            </h4>
          );
        }
        if (clean.startsWith("## ")) {
          return (
            <h3 key={idx} style={{ margin: "12px 0 4px", fontSize: 17.5, fontWeight: 700, borderBottom: "1px solid var(--reading-border)", paddingBottom: 3 }}>
              {renderInlineFormatted(clean.slice(3))}
            </h3>
          );
        }
        if (clean.startsWith("# ")) {
          return (
            <h2 key={idx} style={{ margin: "10px 0 6px", fontSize: 20, fontWeight: 700 }}>
              {renderInlineFormatted(clean.slice(2))}
            </h2>
          );
        }
        if (clean.startsWith("- ") || clean.startsWith("* ")) {
          return (
            <div key={idx} style={{ paddingLeft: 18 + emspCount * 18, textIndent: -12 }}>
              • {renderInlineFormatted(clean.slice(2))}
            </div>
          );
        }
        const isCouplet = /^\d+[a-z]?[.)]\s/.test(clean) || emspCount > 0;
        return (
          <p
            key={idx}
            style={{
              margin: 0,
              paddingLeft: emspCount * 22 + (isCouplet ? 18 : 0),
              textIndent: isCouplet ? -18 : 0,
            }}
          >
            {renderInlineFormatted(clean)}
          </p>
        );
      })}
    </div>
  );
}
