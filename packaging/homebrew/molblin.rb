class Molblin < Formula
  desc "Command-line cheminformatics tools"
  homepage "https://github.com/molblin/molblin"
  # On release, update the version and all three hashes from SHA256SUMS.txt.
  version "0.1.0"
  license any_of: ["MIT", "Apache-2.0"]

  on_macos do
    on_arm do
      url "https://github.com/molblin/molblin/releases/download/molblin-cli-v#{version}/molblin-cli-v#{version}-aarch64-apple-darwin.tar.gz"
      sha256 "0000000000000000000000000000000000000000000000000000000000000000"
    end
    on_intel do
      url "https://github.com/molblin/molblin/releases/download/molblin-cli-v#{version}/molblin-cli-v#{version}-x86_64-apple-darwin.tar.gz"
      sha256 "0000000000000000000000000000000000000000000000000000000000000000"
    end
  end

  on_linux do
    on_intel do
      url "https://github.com/molblin/molblin/releases/download/molblin-cli-v#{version}/molblin-cli-v#{version}-x86_64-unknown-linux-gnu.tar.gz"
      sha256 "0000000000000000000000000000000000000000000000000000000000000000"
    end
  end

  def install
    bin.install "molblin"
  end

  test do
    assert_match "molblin #{version}", shell_output("#{bin}/molblin --version")
  end
end
