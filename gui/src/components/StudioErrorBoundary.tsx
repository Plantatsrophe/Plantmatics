import { Component, type ErrorInfo, type ReactNode } from "react";

interface Props {
  children: ReactNode;
}

interface State {
  error: Error | null;
}

export class StudioErrorBoundary extends Component<Props, State> {
  state: State = { error: null };

  static getDerivedStateFromError(error: Error): State {
    return { error };
  }

  componentDidCatch(error: Error, info: ErrorInfo) {
    console.error("[Plantmatics Studio UI Error]", error, info.componentStack);
  }

  render() {
    if (!this.state.error) return this.props.children;
    return (
      <div
        role="alert"
        data-testid="studio-error-boundary"
        style={{
          minHeight: "100vh",
          display: "grid",
          placeItems: "center",
          padding: 24,
          background: "var(--bg-canvas, #101419)",
          color: "var(--text-primary, #f0f4f8)",
        }}
      >
        <div className="panel-card" style={{ maxWidth: 540, display: "grid", gap: 12 }}>
          <h2 style={{ margin: 0, fontSize: 18 }}>Plantmatics Studio encountered an unexpected UI error</h2>
          <p className="muted" style={{ margin: 0, fontSize: 13 }}>
            Your study databases and saved project files on disk are safe. Reload the interface to continue.
          </p>
          <pre
            style={{
              margin: 0,
              padding: 10,
              borderRadius: 8,
              background: "var(--bg-canvas, #0b0e12)",
              fontSize: 11.5,
              whiteSpace: "pre-wrap",
              wordBreak: "break-word",
            }}
          >
            {this.state.error.message || String(this.state.error)}
          </pre>
          <div style={{ display: "flex", gap: 8 }}>
            <button type="button" className="btn btn-primary" onClick={() => window.location.reload()}>
              Reload Studio
            </button>
            <button type="button" className="btn" onClick={() => this.setState({ error: null })}>
              Try Recovering View
            </button>
          </div>
        </div>
      </div>
    );
  }
}
