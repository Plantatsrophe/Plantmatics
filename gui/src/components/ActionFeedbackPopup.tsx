import { useEffect, useState } from "react";
import { AlertCircle, Bug, Check, CheckCircle2, ChevronDown, ChevronRight, Copy, Info, Undo2, X } from "lucide-react";
import { formatErrorForClipboard, type StructuredErrorInfo } from "../utils/errorCatalog";
import { formatShortcut } from "../utils/formatters";

export type ToastKind = "success" | "error" | "info";

export interface ToastNotice {
  msg: string;
  kind: ToastKind;
  undoable?: boolean;
  error?: StructuredErrorInfo;
}

const ERROR_PATTERN =
  /^(?:error|failed|could not|unable to|exception|blocked)\b|\b(?:failed to|failure:|could not |unable to |denied|rejected|traceback)\b/i;

export function inferToastKind(msg: string): ToastKind {
  return /\[PM-[A-Z]+-\d{3}\]/.test(msg) || ERROR_PATTERN.test(msg.trim()) ? "error" : "success";
}

interface ActionFeedbackPopupProps {
  toast: ToastNotice | null;
  canUndo: boolean;
  onUndo: () => void;
  onReportBug?: (err: StructuredErrorInfo) => void;
  onDismiss: () => void;
}

export function ActionFeedbackPopup({ toast, canUndo, onUndo, onReportBug, onDismiss }: ActionFeedbackPopupProps) {
  const [copied, setCopied] = useState(false);
  const [showTech, setShowTech] = useState(false);

  useEffect(() => {
    setCopied(false);
    setShowTech(false);
  }, [toast]);

  if (!toast) return null;
  const isErr = toast.kind === "error";
  const isInfo = toast.kind === "info";
  const errInfo = isErr ? toast.error : undefined;
  const title = isErr ? (errInfo?.reason || "Error") : isInfo ? "Notice" : "Completed";

  async function handleCopy() {
    const text = errInfo ? formatErrorForClipboard(errInfo) : toast?.msg || "";
    try {
      await navigator.clipboard.writeText(text);
      setCopied(true);
      window.setTimeout(() => setCopied(false), 1800);
    } catch {
      // clipboard unavailable in restricted environments
    }
  }

  return (
    <div
      className={`toast-pill toast-${toast.kind}`}
      role={isErr ? "alert" : "status"}
      aria-live={isErr ? "assertive" : "polite"}
      data-testid="studio-toast"
      data-toast-kind={toast.kind}
    >
      <div className="toast-icon">
        {isErr ? (
          <AlertCircle size={18} color="#FF6B57" />
        ) : isInfo ? (
          <Info size={18} color="var(--stream-info)" />
        ) : (
          <CheckCircle2 size={18} color="var(--stream-pass)" />
        )}
      </div>
      <div className="toast-body">
        <div className="toast-header-row">
          <span className="toast-title">{isErr ? "Error" : title}</span>
          {isErr && errInfo?.code && (
            <span className="toast-code-badge mono-num" data-testid="toast-error-code">
              {errInfo.code}
            </span>
          )}
          {isErr && errInfo?.reason && <span className="toast-reason-label">{errInfo.reason}</span>}
        </div>
        <div className="toast-msg">{errInfo?.detail || toast.msg}</div>
        {isErr && errInfo?.remediation && (
          <div className="toast-fix-hint" data-testid="toast-error-fix">
            <strong>Fix:</strong> {errInfo.remediation}
          </div>
        )}
        {isErr && errInfo && (
          <div className="toast-actions-row">
            <button type="button" className="btn toast-mini-btn" data-testid="toast-copy-btn" onClick={() => void handleCopy()}>
              {copied ? <Check size={11} /> : <Copy size={11} />} {copied ? "Copied" : "Copy"}
            </button>
            {onReportBug && (
              <button
                type="button"
                className="btn toast-mini-btn"
                data-testid="toast-report-bug-btn"
                onClick={() => onReportBug(errInfo)}
              >
                <Bug size={11} /> Report Bug
              </button>
            )}
            {errInfo.technicalDetails && (
              <button
                type="button"
                className="btn btn-ghost toast-mini-btn"
                data-testid="toast-tech-toggle"
                onClick={() => setShowTech((v) => !v)}
              >
                {showTech ? <ChevronDown size={11} /> : <ChevronRight size={11} />} Technical Details
              </button>
            )}
          </div>
        )}
        {isErr && showTech && errInfo?.technicalDetails && (
          <pre className="toast-tech-pre" data-testid="toast-tech-details">
            {errInfo.technicalDetails}
          </pre>
        )}
      </div>
      {toast.undoable && canUndo && (
        <button
          type="button"
          className="btn"
          data-testid="toast-undo-btn"
          style={{ padding: "4px 9px", fontSize: 11.5 }}
          onClick={onUndo}
        >
          <Undo2 size={12} /> Undo ({formatShortcut("Mod+Z")})
        </button>
      )}
      <button
        type="button"
        className="icon-btn toast-close-btn"
        aria-label="Dismiss notification"
        data-testid="toast-dismiss-btn"
        onClick={onDismiss}
      >
        <X size={13} />
      </button>
    </div>
  );
}
