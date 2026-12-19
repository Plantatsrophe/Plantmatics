import { StrictMode } from "react";
import { createRoot } from "react-dom/client";
import "./styles/tokens.css";
import "./styles/studio.css";
import "./styles/workbench.css";
import "./styles/overlays.css";
import "./styles/tutorial.css";
import "./styles/responsive.css";
import { App } from "./App";
import { StudioErrorBoundary } from "./components/StudioErrorBoundary";
import { installVitePreloadErrorRecovery } from "./utils/lazyChunk";

installVitePreloadErrorRecovery();

createRoot(document.getElementById("root")!).render(
  <StrictMode>
    <StudioErrorBoundary>
      <App />
    </StudioErrorBoundary>
  </StrictMode>,
);
