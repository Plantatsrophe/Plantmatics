cask "plantmatics" do
  arch arm: "aarch64", intel: "x86_64"

  version "2.0.0-alpha.5"
  sha256 arm:   :no_check,
         intel: :no_check

  url "https://github.com/Plantatsrophe/Plantmatics/releases/download/v#{version}/Plantmatics.Studio_#{version}_#{arch}.dmg",
      verified: "github.com/Plantatsrophe/Plantmatics/"
  name "Plantmatics Studio"
  desc "Universal vascular-plant morphometrics, ecology, phylogenomics, and monograph studio"
  homepage "https://github.com/Plantatsrophe/Plantmatics"

  livecheck do
    url :url
    strategy :github_latest
  end

  depends_on macos: ">= :sonoma"

  app "Plantmatics Studio.app"

  zap trash: [
    "~/Library/Application Support/edu.unc.herbarium.plantmatics",
    "~/Library/Caches/edu.unc.herbarium.plantmatics",
    "~/Library/Preferences/edu.unc.herbarium.plantmatics.plist",
  ]
end
