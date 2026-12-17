import { ExternalLink, Scale, ShieldCheck } from "lucide-react";

const DINOV3_LICENSE_TEXT = `DINOv3 License (Last Updated: August 19, 2025)

"Agreement" means the terms and conditions for use, reproduction, distribution and modification of the DINO Materials set forth herein.
"DINO Materials" means, collectively, Documentation and the models, software and algorithms, including machine-learning model code, trained model weights, inference-enabling code, training-enabling code, fine-tuning enabling code, and other elements of the foregoing distributed by Meta and made available under this Agreement.
"Documentation" means the specifications, manuals and documentation accompanying DINO Materials distributed by Meta.
"Licensee" or "you" means you, or your employer or any other person or entity (if you are entering into this Agreement on such person or entity's behalf), of the age required under applicable laws, rules or regulations to provide legal consent and that has legal authority to bind your employer or such other person or entity if you are entering in this Agreement on their behalf.
"Meta" or "we" means Meta Platforms Ireland Limited (if you are located in or, if you are an entity, your principal place of business is in the EEA or Switzerland) or Meta Platforms, Inc. (if you are located outside of the EEA or Switzerland).
"Sanctions" means any economic or trade sanctions or restrictions administered or enforced by the United States (including OFAC, the U.S. Department of State and the U.S. Department of Commerce), the United Nations, the European Union, or the United Kingdom.
"Trade Controls" means any of the following: Sanctions and applicable export and import controls.

By using or distributing any portion or element of the DINO Materials, you agree to be bound by this Agreement.

1. License Rights and Redistribution.
a. Grant of Rights. You are granted a non-exclusive, worldwide, non-transferable and royalty-free limited license under Meta's intellectual property or other rights owned by Meta embodied in the DINO Materials to use, reproduce, distribute, copy, create derivative works of, and make modifications to the DINO Materials.
b. Redistribution and Use.
i. Distribution of DINO Materials, and any derivative works thereof, are subject to the terms of this Agreement. If you distribute or make the DINO Materials, or any derivative works thereof, available to a third party, you may only do so under the terms of this Agreement and you shall provide a copy of this Agreement with any such DINO Materials.
ii. If you submit for publication the results of research you perform on, using, or otherwise in connection with DINO Materials, you must acknowledge the use of DINO Materials in your publication.
iii. Your use of the DINO Materials must comply with applicable laws and regulations, including Trade Control Laws and applicable privacy and data protection laws.
iv. Your use of the DINO Materials will not involve or encourage others to reverse engineer, decompile or discover the underlying components of the DINO Materials.
v. You are not the target of Trade Controls and your use of DINO Materials must comply with Trade Controls. You agree not to use, or permit others to use, DINO Materials for any activities subject to ITAR or end uses prohibited by Trade Controls, including those related to military or warfare purposes, nuclear industries or applications, espionage, or the development or use of guns or illegal weapons.

2. User Support. Your use of the DINO Materials is done at your own discretion; Meta does not process any information nor provide any service in relation to such use. Meta is under no obligation to provide any support services for the DINO Materials. Any support provided is "as is", "with all faults", and without warranty of any kind.

3. Disclaimer of Warranty. UNLESS REQUIRED BY APPLICABLE LAW, THE DINO MATERIALS AND ANY OUTPUT AND RESULTS THEREFROM ARE PROVIDED ON AN "AS IS" BASIS, WITHOUT WARRANTIES OF ANY KIND, AND META DISCLAIMS ALL WARRANTIES OF ANY KIND, BOTH EXPRESS AND IMPLIED, INCLUDING, WITHOUT LIMITATION, ANY WARRANTIES OF TITLE, NON-INFRINGEMENT, MERCHANTABILITY, OR FITNESS FOR A PARTICULAR PURPOSE. YOU ARE SOLELY RESPONSIBLE FOR DETERMINING THE APPROPRIATENESS OF USING OR REDISTRIBUTING THE DINO MATERIALS AND ASSUME ANY RISKS ASSOCIATED WITH YOUR USE OF THE DINO MATERIALS AND ANY OUTPUT AND RESULTS.

4. Limitation of Liability. IN NO EVENT WILL META OR ITS AFFILIATES BE LIABLE UNDER ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, TORT, NEGLIGENCE, PRODUCTS LIABILITY, OR OTHERWISE, ARISING OUT OF THIS AGREEMENT, FOR ANY LOST PROFITS OR ANY DIRECT OR INDIRECT, SPECIAL, CONSEQUENTIAL, INCIDENTAL, EXEMPLARY OR PUNITIVE DAMAGES, EVEN IF META OR ITS AFFILIATES HAVE BEEN ADVISED OF THE POSSIBILITY OF ANY OF THE FOREGOING.

5. Intellectual Property.
a. Subject to Meta's ownership of DINO Materials and derivatives made by or for Meta, with respect to any derivative works and modifications of the DINO Materials that are made by you, as between you and Meta, you are and will be the owner of such derivative works and modifications.
b. If you institute litigation or other proceedings against Meta or any entity alleging that the DINO Materials, outputs or results constitute infringement of intellectual property or other rights owned or licensable by you, then any licenses granted to you under this Agreement shall terminate as of the date such litigation or claim is filed or instituted. You will indemnify and hold harmless Meta from and against any claim by any third party arising out of or related to your use or distribution of the DINO Materials.

6. Term and Termination. Meta may terminate this Agreement if you are in breach of any term or condition of this Agreement. Upon termination of this Agreement, you shall delete and cease use of the DINO Materials. Sections 3, 4 and 7 shall survive the termination of this Agreement.

7. Governing Law and Jurisdiction. Governed by the laws of the State of California; exclusive jurisdiction in the courts of California.

8. Modifications and Amendments. Meta may modify this Agreement from time to time; see packaging/licenses/LICENSE_DINOV3.md for the verbatim bundled license file.`;

export function HelpLegalNoticesTab() {
  return (
    <div style={{ display: "grid", gap: 11, maxHeight: 470, overflowY: "auto", paddingRight: 4 }} data-testid="help-legal-notices-panel">
      <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 6 }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          <strong style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 13 }}>
            <Scale size={14} color="var(--accent-botanical)" />
            Plantmatics Studio &bull; GNU AGPL-3.0 Appropriate Legal Notice
          </strong>
          <span className="status-badge pass">AGPL-3.0-only</span>
        </div>
        <div style={{ fontSize: 12, lineHeight: 1.5 }}>
          Copyright &copy; 2026 J. Brandon Fuller and the University of North Carolina at Chapel Hill Herbarium (NCU).
          This program is free software: licensees may convey and/or modify it under the terms of the{" "}
          <strong>GNU Affero General Public License version 3</strong> (see bundled <code>LICENSE</code> and <code>NOTICE</code>).
          <strong> THERE IS NO WARRANTY FOR THE PROGRAM</strong>, to the extent permitted by applicable law (AGPL-3.0 &sect;&sect; 15&ndash;16).
        </div>
        <div style={{ display: "flex", gap: 10, flexWrap: "wrap", fontSize: 11.5 }}>
          <a href="https://github.com/Plantatsrophe/Plantmatics" target="_blank" rel="noopener noreferrer" style={{ display: "inline-flex", alignItems: "center", gap: 4, color: "var(--accent-botanical)" }}>
            <ExternalLink size={12} /> Complete Corresponding Source (GitHub)
          </a>
          <a href="https://www.gnu.org/licenses/agpl-3.0.html" target="_blank" rel="noopener noreferrer" style={{ display: "inline-flex", alignItems: "center", gap: 4, color: "var(--accent-botanical)" }}>
            <ExternalLink size={12} /> View GNU AGPL v3.0 Full Text
          </a>
        </div>
      </div>

      <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 6 }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          <strong style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 12.5 }}>
            <ShieldCheck size={14} color="var(--stream-pass)" />
            LeafMachine3 (&sect; 7(b) Mandatory Attribution) &amp; Ultralytics YOLO26
          </strong>
          <span className="chip" style={{ fontSize: 10.5 }}>AGPL-3.0-only</span>
        </div>
        <pre className="toast-tech-pre" style={{ margin: 0, padding: "7px 10px", fontSize: 11.5 }} data-testid="lm3-section7b-attribution">
          LeafMachine3 by William Weaver, University of Michigan -- https://leafmachine.org
        </pre>
        <div className="muted" style={{ fontSize: 11.5, lineHeight: 1.45 }}>
          Cite: Weaver, W. N. (2026) <em>LeafMachine3</em> (<a href="https://leafmachine.org" target="_blank" rel="noopener noreferrer" style={{ color: "var(--accent-botanical)" }}>leafmachine.org</a>) and Weaver &amp; Smith (2023), <em>Applications in Plant Sciences</em> 11(5): e11548.
          YOLO26 detection, segmentation, and 31-keypoint pose checkpoints and inference utilities incorporate Ultralytics software (Copyright Ultralytics Inc., AGPL-3.0).
        </div>
      </div>

      <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 6 }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          <strong style={{ fontSize: 12.5 }}>Meta DINOv3 Materials (Ruler Classifier &amp; Segmentation Teachers)</strong>
          <span className="chip" style={{ fontSize: 10.5 }}>DINOv3-License</span>
        </div>
        <div className="muted" style={{ fontSize: 11.5 }}>
          Research publications using results from DINOv3 Materials must acknowledge Meta DINOv3 (&sect; 1.b.ii). Full verbatim agreement (bundled at <code>packaging/licenses/LICENSE_DINOV3.md</code>):
        </div>
        <pre className="toast-tech-pre" style={{ maxHeight: 135, margin: 0, fontSize: 10.5, whiteSpace: "pre-wrap" }} data-testid="dinov3-license-text">
          {DINOV3_LICENSE_TEXT}
        </pre>
      </div>
    </div>
  );
}
