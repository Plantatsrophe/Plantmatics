import { expect, test, type APIRequestContext } from "@playwright/test";

async function cleanupProfile(request: APIRequestContext, username: string, passwords: string[]) {
  for (const password of passwords) {
    const loginRes = await request.post("/api/v2/auth/login", {
      data: { username, password, stay_signed_in: false },
    });
    if (!loginRes.ok()) continue;
    const body = (await loginRes.json()) as { token?: string };
    if (!body.token) continue;
    await request.post("/api/v2/auth/delete-account", {
      headers: { "X-Plantmatics-User-Token": body.token },
      data: { current_password: password },
    });
    return;
  }
}

test.describe("Researcher Profiles, Cross-User Isolation & .pmproj Project Images", () => {
  test("creates isolated password-protected researcher profiles, saves/restores project state & .pmproj across users, and supports password change + self-delete", async ({ page, request }) => {
    try {
      // 1) First launch (NO wizard_done bypass) shows Create Researcher Profile gate
      await page.goto("/");
      await expect(page.getByTestId("researcher-auth-gate")).toBeVisible({ timeout: 15_000 });
      await page.getByTestId("auth-username-input").fill("alice_bot");
      await page.getByTestId("auth-displayname-input").fill("Dr. Alice Botanist");
      await page.getByTestId("auth-password-input").fill("alice-pass-1");
      await page.getByTestId("auth-confirm-password-input").fill("alice-pass-1");
      await page.getByTestId("auth-submit-btn").click();

      await expect(page.getByTestId("researcher-auth-gate")).toHaveCount(0, { timeout: 10_000 });
      await expect(page.getByTestId("topbar-user-menu-btn")).toContainText("Dr. Alice Botanist");

      // Dismiss Install Wizard if it auto-opened on first launch
      const wizClose = page.getByTestId("wizard-close-btn");
      if (await wizClose.isVisible({ timeout: 2000 }).catch(() => false)) {
        await wizClose.click();
      }

      // 2) Alice creates a Live Study, turns off Genomics in Pipeline, and clicks Save
      await page.getByTestId("welcome-new-study-btn").click();
      await page.getByTestId("new-study-name-input").fill("Alice Packera Revision");
      await page.getByTestId("new-study-genus-input").fill("Packera");
      await page.getByTestId("new-study-next-btn").click();
      await page.getByTestId("intake-mode-local").click();
      await page.getByTestId("new-study-next-btn").click();
      await page.getByTestId("new-study-create-btn").click();
      await expect(page.getByTestId("new-study-modal")).toHaveCount(0, { timeout: 10_000 });

      // Toggle off Genomics modality in Pipeline and explicitly save project state
      await expect(page.getByTestId("toggle-stage-genomics")).toHaveAttribute("aria-checked", "true", { timeout: 10_000 });
      await page.getByTestId("toggle-stage-genomics").click();
      await expect(page.getByTestId("toggle-stage-genomics")).toHaveAttribute("aria-checked", "false");
      await page.getByTestId("topbar-save-project-btn").click();
      await expect(page.getByTestId("studio-toast")).toContainText("Saved project", { timeout: 10_000 });

      // Export a portable .pmproj project image via the Profile Menu
      const downloadPromise = page.waitForEvent("download");
      await page.getByTestId("topbar-user-menu-btn").click();
      await page.getByTestId("usermenu-export-pmproj-btn").click();
      const download = await downloadPromise;
      expect(download.suggestedFilename()).toMatch(/\.pmproj$/);
      const pmprojPath = await download.path();
      expect(pmprojPath).toBeTruthy();

      // 3) Alice clicks Lock / Switch Researcher -> workstation immediately locks
      await page.getByTestId("topbar-user-menu-btn").click();
      await page.getByTestId("usermenu-lock-switch-btn").click();
      await expect(page.getByTestId("researcher-auth-gate")).toBeVisible({ timeout: 10_000 });

      // Wrong password rejected cleanly
      await page.getByTestId("auth-profile-card-alice_bot").click();
      await page.getByTestId("auth-password-input").fill("wrong-password");
      await page.getByTestId("auth-submit-btn").click();
      await expect(page.getByTestId("auth-error-banner")).toContainText("Invalid");

      // 4) Researcher B (Bob) creates a separate profile on the same shared workstation
      await page.getByTestId("auth-mode-register-btn").click();
      await page.getByTestId("auth-username-input").fill("bob_ferns");
      await page.getByTestId("auth-displayname-input").fill("Dr. Bob Fern");
      await page.getByTestId("auth-password-input").fill("bob-pass-2");
      await page.getByTestId("auth-confirm-password-input").fill("bob-pass-2");
      await page.getByTestId("auth-submit-btn").click();

      await expect(page.getByTestId("researcher-auth-gate")).toHaveCount(0, { timeout: 10_000 });
      await expect(page.getByTestId("topbar-user-menu-btn")).toContainText("Dr. Bob Fern");

      // Strict isolation: Alice's study is NOT visible in Bob's Recent Studies
      await expect(page.getByTestId("recent-studies-section")).not.toContainText("Alice Packera Revision");

      // 5) Bob opens Alice's exported .pmproj file -> restores full study & disabled Genomics toggle!
      const fileInput = page.locator('[data-testid="welcome-import-pmproj-btn"] input[type="file"]');
      await fileInput.setInputFiles(pmprojPath!);
      await expect(page.getByTestId("studio-toast")).toContainText("Opened project image", { timeout: 15_000 });
      await expect(page.getByTestId("study-mode-pill")).toContainText("Alice Packera Revision", { timeout: 10_000 });
      await expect(page.getByTestId("toggle-stage-genomics")).toHaveAttribute("aria-checked", "false");

      // 6) Bob updates his own password and deletes his own local profile via Settings -> Curator
      await page.getByTestId("topbar-user-menu-btn").click();
      await page.getByTestId("usermenu-profile-settings-btn").click();
      await expect(page.getByTestId("settings-account-security-card")).toBeVisible({ timeout: 8_000 });
      await page.getByTestId("account-current-pw-input").fill("bob-pass-2");
      await page.getByTestId("account-new-pw-input").fill("bob-pass-new");
      await page.getByTestId("account-change-pw-btn").click();
      await expect(page.getByTestId("studio-toast")).toContainText("Updated researcher account password", { timeout: 8_000 });

      await page.getByTestId("account-delete-open-btn").click();
      await page.getByTestId("account-delete-pw-input").fill("bob-pass-new");
      await page.getByTestId("account-delete-confirm-btn").click();
      await expect(page.getByTestId("researcher-auth-gate")).toBeVisible({ timeout: 10_000 });
      await expect(page.getByTestId("auth-profile-card-bob_ferns")).toHaveCount(0);
    } finally {
      // Restore 0-user state in shared Playwright workspace so subsequent specs run cleanly
      await cleanupProfile(request, "bob_ferns", ["bob-pass-new", "bob-pass-2"]);
      await cleanupProfile(request, "alice_bot", ["alice-pass-1"]);
    }
  });
});
