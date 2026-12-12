import { useEffect, useRef } from "react";
import type { ReactNode } from "react";

interface ModalShellProps {
  open: boolean;
  ariaLabel: string;
  testId: string;
  width?: string;
  onClose: () => void;
  closeOnBackdrop?: boolean;
  children: ReactNode;
}

const FOCUSABLE_SEL =
  'button:not([disabled]), [href], input:not([disabled]), select:not([disabled]), textarea:not([disabled]), [tabindex]:not([tabindex="-1"])';

export function ModalShell(props: ModalShellProps) {
  const cardRef = useRef<HTMLDivElement>(null);
  const prevFocusRef = useRef<HTMLElement | null>(null);
  const onCloseRef = useRef(props.onClose);
  onCloseRef.current = props.onClose;

  useEffect(() => {
    if (!props.open) return;
    prevFocusRef.current = document.activeElement as HTMLElement | null;
    const card = cardRef.current;
    const focusFirst = () => {
      if (!card) return;
      const first = card.querySelector<HTMLElement>(FOCUSABLE_SEL);
      if (first && !card.contains(document.activeElement)) {
        first.focus();
      }
    };
    const tid = window.setTimeout(focusFirst, 15);

    function onKeyDown(e: KeyboardEvent) {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopImmediatePropagation();
        onCloseRef.current();
        return;
      }
      if (e.key === "Tab" && card) {
        const nodes = Array.from(card.querySelectorAll<HTMLElement>(FOCUSABLE_SEL));
        if (nodes.length === 0) return;
        const first = nodes[0];
        const last = nodes[nodes.length - 1];
        if (e.shiftKey && document.activeElement === first) {
          e.preventDefault();
          last.focus();
        } else if (!e.shiftKey && document.activeElement === last) {
          e.preventDefault();
          first.focus();
        }
      }
    }
    window.addEventListener("keydown", onKeyDown, true);
    return () => {
      window.clearTimeout(tid);
      window.removeEventListener("keydown", onKeyDown, true);
      prevFocusRef.current?.focus?.();
    };
  }, [props.open]);

  if (!props.open) return null;

  return (
    <div
      className="modal-backdrop"
      role="dialog"
      aria-modal="true"
      aria-label={props.ariaLabel}
      data-testid={props.testId}
      onClick={() => {
        if (props.closeOnBackdrop !== false) props.onClose();
      }}
    >
      <div
        ref={cardRef}
        className="modal-card"
        style={props.width ? { width: props.width } : undefined}
        onClick={(e) => e.stopPropagation()}
      >
        {props.children}
      </div>
    </div>
  );
}
