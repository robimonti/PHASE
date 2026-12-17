import AppKit
import Foundation
import SwiftUI

/// Colours of the PHASE design system (ui/shared/phase.css), light appearance.
private enum Theme {
    static let background = Color(red: 0.961, green: 0.961, blue: 0.969)   // --bg-app #F5F5F7
    static let sidebar = Color(red: 0.933, green: 0.933, blue: 0.945)      // --bg-sidebar #EEEEF1
    static let sunken = Color(red: 0.941, green: 0.941, blue: 0.953)       // --bg-sunken #F0F0F3
    static let border = Color(red: 0.882, green: 0.882, blue: 0.898)       // --border #E1E1E5
    static let separator = Color.black.opacity(0.075)                      // --separator
    static let ink = Color(red: 0.122, green: 0.125, blue: 0.137)          // --text #1F2023
    static let muted = Color(red: 0.333, green: 0.341, blue: 0.357)        // --text-secondary #55575B
    static let faint = Color(red: 0.400, green: 0.408, blue: 0.424)        // --text-tertiary #66686C
    static let blue = Color(red: 0.208, green: 0.396, blue: 0.812)         // --phase-blue #3565CF
    static let blueText = Color(red: 0.173, green: 0.341, blue: 0.710)     // --phase-blue-text #2C57B5
    static let pink = Color(red: 0.796, green: 0.180, blue: 0.424)         // --phase-pink #CB2E6C
    static let selected = Color(red: 0.208, green: 0.396, blue: 0.812).opacity(0.12)
    static let field = Color(red: 0.463, green: 0.463, blue: 0.502).opacity(0.11)
    static let successText = Color(red: 0.122, green: 0.478, blue: 0.239) // #1F7A3D
    static let successFill = Color(red: 0.918, green: 0.961, blue: 0.933) // #EAF5EE
    static let successDot = Color(red: 0.184, green: 0.639, blue: 0.353)  // #2FA35A
    static let warningText = Color(red: 0.541, green: 0.322, blue: 0.0)   // #8A5200
    static let warningFill = Color(red: 0.992, green: 0.957, blue: 0.894) // #FDF4E4
    static let dangerText = Color(red: 0.706, green: 0.184, blue: 0.184)  // #B42F2F
    static let dangerFill = Color(red: 0.984, green: 0.925, blue: 0.925)  // #FBECEC
}

@MainActor
final class InstallerModel: ObservableObject {
    let steps = ["Welcome", "MATLAB", "SNAP", "Python", "Destination", "Installation", "Finish"]
    let resources = Bundle.main.resourceURL!
    @Published var page = 0
    @Published var matlab = ""
    @Published var snap = "/Applications/esa-snap/bin/gpt"
    @Published var python = ""
    @Published var destination = FileManager.default.homeDirectoryForCurrentUser
        .appendingPathComponent("Library/Application Support/PHASE").path
    @Published var error = ""
    @Published var details = ""
    @Published var installing = false
    @Published var installed = false
    @Published var trustBundledTools = false
    private var activeProcess: Process?

    var bundledRuntime: Bool {
        FileManager.default.fileExists(atPath: resources.appendingPathComponent("StaMPS/matlab/stamps.m").path)
            && FileManager.default.fileExists(atPath: resources.appendingPathComponent("TRAIN/matlab/aps_linear.m").path)
    }

    init() {
        let apps = (try? FileManager.default.contentsOfDirectory(atPath: "/Applications")) ?? []
        for name in apps.filter({ $0.hasPrefix("MATLAB_R") && $0.hasSuffix(".app") }).sorted().reversed() {
            let candidate = "/Applications/\(name)/bin/matlab"
            if FileManager.default.isExecutableFile(atPath: candidate) {
                matlab = candidate
                break
            }
        }
        let finder = resources.appendingPathComponent("find-python-macos.sh").path
        let process = Process()
        process.executableURL = URL(fileURLWithPath: "/bin/sh")
        process.arguments = [finder]
        let output = Pipe()
        process.standardOutput = output
        process.standardError = Pipe()
        if (try? process.run()) != nil {
            process.waitUntilExit()
            if process.terminationStatus == 0 {
                python = String(data: output.fileHandleForReading.readDataToEndOfFile(),
                                encoding: .utf8)?.trimmingCharacters(in: .whitespacesAndNewlines) ?? ""
            }
        }
    }

    func chooseExecutable(for field: String) {
        let panel = NSOpenPanel()
        panel.canChooseFiles = true
        panel.canChooseDirectories = false
        panel.treatsFilePackagesAsDirectories = true
        panel.allowsOtherFileTypes = true
        panel.message = "Select the \(field) executable"
        guard panel.runModal() == .OK, let path = panel.url?.path else { return }
        switch field {
        case "MATLAB": matlab = path
        case "SNAP gpt": snap = path
        default: python = path
        }
        error = ""
    }

    func chooseDestination() {
        let panel = NSOpenPanel()
        panel.canChooseFiles = false
        panel.canChooseDirectories = true
        panel.canCreateDirectories = true
        panel.message = "Choose the PHASE installation folder"
        if panel.runModal() == .OK, let path = panel.url?.path {
            destination = path
            error = ""
        }
    }

    func next() {
        error = ""
        if page == 1 && !FileManager.default.isExecutableFile(atPath: matlab) {
            error = "Select a valid MATLAB executable to continue."
            return
        }
        if page == 2 && !FileManager.default.isExecutableFile(atPath: snap) {
            error = "Select a valid ESA SNAP gpt executable to continue."
            return
        }
        if page == 3 && !validPython() {
            error = "Select Python 3.10 or newer with venv to continue."
            return
        }
        if page == 4 {
            let normalized = (destination as NSString).expandingTildeInPath
            if normalized.isEmpty || normalized == "/" || normalized == FileManager.default.homeDirectoryForCurrentUser.path {
                error = "Choose a dedicated installation folder."
                return
            }
            destination = normalized
            page = 5
            startInstallation()
            return
        }
        page = min(page + 1, 6)
    }

    private func validPython() -> Bool {
        guard FileManager.default.isExecutableFile(atPath: python) else { return false }
        let process = Process()
        process.executableURL = URL(fileURLWithPath: python)
        process.arguments = ["-c", "import sys,venv; sys.exit(0 if sys.version_info >= (3,10) else 1)"]
        process.standardOutput = Pipe()
        process.standardError = Pipe()
        guard (try? process.run()) != nil else { return false }
        process.waitUntilExit()
        return process.terminationStatus == 0
    }

    func startInstallation() {
        guard !installing else { return }
        installing = true
        installed = false
        error = ""
        details = "Preparing PHASE engine and Python environment…"
        let process = Process()
        process.executableURL = URL(fileURLWithPath: python)
        process.arguments = [resources.appendingPathComponent("install-phase-unix.py").path,
                             "--source", resources.appendingPathComponent("engine").path,
                             "--python", python, "--matlab", matlab, "--gpt", snap,
                             "--prefix", destination]
        if bundledRuntime {
            process.arguments! += ["--stamps", resources.appendingPathComponent("StaMPS").path,
                                   "--train", resources.appendingPathComponent("TRAIN").path]
            if trustBundledTools {
                process.arguments!.append("--trust-bundled-macos-tools")
            }
        }
        let log = FileManager.default.temporaryDirectory
            .appendingPathComponent("phase-install-\(UUID().uuidString).log")
        FileManager.default.createFile(atPath: log.path, contents: nil)
        guard let handle = FileHandle(forWritingAtPath: log.path) else {
            installing = false
            error = "Could not create the installation log."
            return
        }
        process.standardOutput = handle
        process.standardError = handle
        process.terminationHandler = { [weak self] finished in
            try? handle.close()
            let output = (try? String(contentsOf: log, encoding: .utf8)) ?? ""
            DispatchQueue.main.async {
                guard let self else { return }
                self.activeProcess = nil
                self.installing = false
                self.details = output
                if finished.terminationStatus == 0 {
                    self.installed = true
                    self.page = 6
                } else {
                    self.error = output.isEmpty ? "Installation failed. Check the selected paths." : output
                }
            }
        }
        do {
            try process.run()
            activeProcess = process
        } catch {
            try? handle.close()
            installing = false
            self.error = "Unable to start installation: \(error.localizedDescription)"
        }
    }

    func launch() {
        let app = URL(fileURLWithPath: destination).appendingPathComponent("PHASE.app")
        if NSWorkspace.shared.open(app) {
            NSApplication.shared.terminate(nil)
        } else {
            error = "PHASE was installed, but could not launch automatically. Open it from ~/Applications."
        }
    }
}

private struct Card<Content: View>: View {
    @ViewBuilder let content: Content
    var body: some View {
        content
            .padding(20)
            .frame(maxWidth: .infinity, alignment: .leading)
            .background(.white, in: RoundedRectangle(cornerRadius: 12, style: .continuous))
            .overlay(RoundedRectangle(cornerRadius: 12, style: .continuous).stroke(Color.black.opacity(0.06), lineWidth: 0.5))
            .shadow(color: .black.opacity(0.05), radius: 1, y: 1)
    }
}

/// Status message in the style of the app's run callouts.
private struct Callout: View {
    enum Kind { case info, success, warning, danger }
    let kind: Kind
    let title: String
    let text: String
    private var colors: (Color, Color) {
        switch kind {
        case .info: return (Theme.blueText, Theme.selected)
        case .success: return (Theme.successText, Theme.successFill)
        case .warning: return (Theme.warningText, Theme.warningFill)
        case .danger: return (Theme.dangerText, Theme.dangerFill)
        }
    }
    var body: some View {
        VStack(alignment: .leading, spacing: 4) {
            Text(title).font(.system(size: 13, weight: .semibold)).foregroundStyle(colors.0)
            if !text.isEmpty {
                Text(text).font(.system(size: 12)).foregroundStyle(Theme.ink)
                    .textSelection(.enabled).fixedSize(horizontal: false, vertical: true)
            }
        }
        .padding(.horizontal, 16).padding(.vertical, 12)
        .frame(maxWidth: .infinity, alignment: .leading)
        .background(colors.1, in: RoundedRectangle(cornerRadius: 10, style: .continuous))
    }
}

private struct PhaseButtonStyle: ButtonStyle {
    var primary = false
    @Environment(\.isEnabled) private var enabled

    func makeBody(configuration: Configuration) -> some View {
        configuration.label
            .font(.system(size: 13, weight: primary ? .semibold : .medium))
            .foregroundStyle(primary ? Color.white : Theme.blueText)
            .padding(.horizontal, 16)
            .frame(minWidth: 84, minHeight: 30)
            .background(primary ? Theme.blue : Theme.selected,
                        in: RoundedRectangle(cornerRadius: 8, style: .continuous))
            .opacity(enabled ? (configuration.isPressed ? 0.8 : 1) : 0.4)
            .contentShape(RoundedRectangle(cornerRadius: 8))
    }
}

private struct PathField: View {
    let title: String
    @Binding var value: String
    let browse: () -> Void
    var body: some View {
        VStack(alignment: .leading, spacing: 6) {
            Text(title).font(.system(size: 12, weight: .medium)).foregroundStyle(Theme.ink)
            HStack(spacing: 8) {
                TextField("Select a path", text: $value)
                    .textFieldStyle(.plain)
                    .font(.system(size: 12, design: .monospaced))
                    .foregroundStyle(Theme.ink)
                    .padding(.horizontal, 10)
                    .frame(height: 30)
                    .background(Theme.field, in: RoundedRectangle(cornerRadius: 8, style: .continuous))
                Button("Browse…", action: browse).buttonStyle(PhaseButtonStyle())
            }
        }
    }
}

/// The PHASE logo shipped next to the installer; a text mark if it is missing.
private struct Logo: View {
    let resources: URL
    var body: some View {
        if let image = ["installer-logo.png", "PHASE_logo.png"].lazy
            .compactMap({ NSImage(contentsOf: resources.appendingPathComponent($0)) }).first {
            Image(nsImage: image).resizable().interpolation(.high).scaledToFit()
                .accessibilityLabel("PHASE")
        } else {
            Text("phase").font(.system(size: 34, weight: .bold)).foregroundStyle(Theme.blue)
        }
    }
}

private struct InstallerView: View {
    @StateObject private var model = InstallerModel()
    private let titles = ["Install PHASE", "MATLAB", "ESA SNAP", "Python", "Destination", "Installing PHASE", "PHASE is installed"]
    private let subtitles = [
        "One PHASE installation for all your projects.",
        "Choose the MATLAB installation PHASE runs in.",
        "Choose the ESA SNAP Graph Processing Tool used for preprocessing.",
        "PHASE uses Python for downloads and data utilities.",
        "Choose where the app and its processing engine are installed.",
        "Copying the app and preparing its Python environment.",
        "Open PHASE and create or open a project."
    ]

    var body: some View {
        HStack(spacing: 0) {
            sidebar.frame(width: 236)
            VStack(spacing: 0) {
                ScrollView {
                    VStack(alignment: .leading, spacing: 20) {
                        VStack(alignment: .leading, spacing: 6) {
                            Text("Step \(model.page + 1) of \(model.steps.count)")
                                .font(.system(size: 12, weight: .semibold)).foregroundStyle(Theme.pink)
                            Text(titles[model.page]).font(.system(size: 24, weight: .semibold)).foregroundStyle(Theme.ink)
                            Text(subtitles[model.page]).font(.system(size: 13)).foregroundStyle(Theme.muted)
                        }
                        pageContent
                        if !model.error.isEmpty {
                            Callout(kind: .danger, title: model.page == 5 ? "Installation stopped" : "Check this step",
                                    text: model.error)
                        }
                    }
                    .frame(maxWidth: 640, alignment: .leading)
                    .frame(maxWidth: .infinity, alignment: .leading)
                    .padding(.horizontal, 36).padding(.top, 34).padding(.bottom, 24)
                }
                footer
            }
            .background(Theme.background)
        }
        .frame(width: 920, height: 640)
        .background(Theme.background)
        .preferredColorScheme(.light)
    }

    private var sidebar: some View {
        VStack(alignment: .leading, spacing: 0) {
            Logo(resources: model.resources)
                .frame(maxWidth: .infinity, maxHeight: 108, alignment: .leading)
                .padding(.horizontal, 4).padding(.top, 6).padding(.bottom, 24)
            Text("Setup").font(.system(size: 11, weight: .semibold)).foregroundStyle(Theme.faint)
                .padding(.horizontal, 10).padding(.bottom, 6)
            ForEach(model.steps.indices, id: \.self) { index in
                let current = index == model.page
                let done = index < model.page
                HStack(spacing: 10) {
                    ZStack {
                        if done {
                            Image(systemName: "checkmark").font(.system(size: 10, weight: .bold)).foregroundStyle(Theme.successDot)
                        } else {
                            Text("\(index + 1)").font(.system(size: 11, weight: .medium).monospacedDigit())
                                .foregroundStyle(current ? Theme.blueText : Theme.faint)
                        }
                    }.frame(width: 16)
                    Text(model.steps[index])
                        .font(.system(size: 13, weight: current ? .semibold : .regular))
                        .foregroundStyle(current ? Theme.blueText : Theme.ink)
                    Spacer()
                }
                .padding(.horizontal, 10).frame(height: 30)
                .background(current ? Theme.selected : .clear, in: RoundedRectangle(cornerRadius: 7, style: .continuous))
            }
            Spacer()
            VStack(alignment: .leading, spacing: 2) {
                Text("PHASE v7.6.1 preview").font(.system(size: 11, weight: .medium)).foregroundStyle(Theme.muted)
                Text("By Roberto Monti and pyccino").font(.system(size: 11)).foregroundStyle(Theme.faint)
            }.padding(.horizontal, 10)
        }
        .padding(.horizontal, 12).padding(.vertical, 18)
        .background(Theme.sidebar)
        .overlay(alignment: .trailing) { Theme.separator.frame(width: 1) }
    }

    @ViewBuilder private var pageContent: some View {
        switch model.page {
        case 0:
            Card {
                VStack(alignment: .leading, spacing: 12) {
                    Text("What this installer does").font(.system(size: 15, weight: .semibold)).foregroundStyle(Theme.ink)
                    ForEach([("checkmark.circle", "Checks MATLAB, ESA SNAP and Python"),
                             ("arrow.down.circle", "Installs the PHASE app and processing engine"),
                             ("waveform.path", model.bundledRuntime ? "Includes the Apple Silicon StaMPS and TRAIN runtime" : "Installs without the PSI runtime"),
                             ("app", "Adds PHASE.app to your Applications folder")], id: \.1) { item in
                        Label { Text(item.1) } icon: { Image(systemName: item.0).foregroundStyle(Theme.blue) }
                            .font(.system(size: 13)).foregroundStyle(Theme.ink)
                    }
                }
            }
            Callout(kind: .info, title: "Install once. Create projects anywhere.",
                    text: "Your project folders and results stay separate from the app, also after updates.")
        case 1:
            Card {
                VStack(alignment: .leading, spacing: 10) {
                    PathField(title: "MATLAB executable", value: $model.matlab) { model.chooseExecutable(for: "MATLAB") }
                    Text(model.matlab.isEmpty ? "MATLAB was not found. Select it manually." : "MATLAB found. You can choose another installation.")
                        .font(.system(size: 12)).foregroundStyle(Theme.muted)
                }
            }
        case 2:
            Card {
                VStack(alignment: .leading, spacing: 10) {
                    PathField(title: "SNAP gpt executable", value: $model.snap) { model.chooseExecutable(for: "SNAP gpt") }
                    Text("ESA SNAP is installed separately. PHASE uses this tool for preprocessing.")
                        .font(.system(size: 12)).foregroundStyle(Theme.muted)
                }
            }
        case 3:
            Card {
                VStack(alignment: .leading, spacing: 10) {
                    PathField(title: "Python 3.10 or newer", value: $model.python) { model.chooseExecutable(for: "Python") }
                    Text("The installer creates a separate Python environment for PHASE.")
                        .font(.system(size: 12)).foregroundStyle(Theme.muted)
                }
            }
        case 4:
            Card {
                VStack(alignment: .leading, spacing: 12) {
                    PathField(title: "PHASE installation folder", value: $model.destination) { model.chooseDestination() }
                    Text("PHASE.app also appears in ~/Applications. Projects can be stored anywhere and are not changed by reinstalling or updating PHASE.")
                        .font(.system(size: 12)).foregroundStyle(Theme.muted)
                }
            }
            if model.bundledRuntime {
                Card {
                    VStack(alignment: .leading, spacing: 8) {
                        Label("StaMPS PSI runtime included", systemImage: "checkmark.circle.fill")
                            .font(.system(size: 13, weight: .semibold)).foregroundStyle(Theme.successText)
                        Toggle("Trust the 10 bundled StaMPS command-line tools", isOn: $model.trustBundledTools)
                            .font(.system(size: 13)).foregroundStyle(Theme.ink)
                        Text("Optional. After checking their SHA-256 hashes, the installer removes quarantine only from these PHASE tools, so macOS does not ask to approve each one during PSI. Gatekeeper stays on for everything else. Leave off to approve each tool yourself.")
                            .font(.system(size: 11)).foregroundStyle(Theme.muted)
                    }
                }
            } else {
                Callout(kind: .warning, title: "StaMPS PSI runtime not included",
                        text: "This installer does not contain the StaMPS and TRAIN runtime.")
            }
        case 5:
            Card {
                HStack(alignment: .top, spacing: 14) {
                    if model.installing { ProgressView().controlSize(.regular) }
                    VStack(alignment: .leading, spacing: 4) {
                        Text(model.installing ? "Installing PHASE…" : "Installation stopped")
                            .font(.system(size: 15, weight: .semibold)).foregroundStyle(Theme.ink)
                        Text(model.installing ? "Copying the app and the processing runtime, then preparing the Python packages. This can take a few minutes." : "Check the message below, then retry.")
                            .font(.system(size: 12)).foregroundStyle(Theme.muted)
                        if !model.installing {
                            Button("Retry installation") { model.startInstallation() }
                                .buttonStyle(PhaseButtonStyle(primary: true)).padding(.top, 8)
                        }
                    }
                }
            }
        default:
            Callout(kind: .success, title: "PHASE is ready",
                    text: "The app is in ~/Applications. Create or open a project from PHASE; project folders can be anywhere.")
            Card {
                VStack(alignment: .leading, spacing: 6) {
                    Text("Installation folder").font(.system(size: 12, weight: .medium)).foregroundStyle(Theme.ink)
                    Text(model.destination).font(.system(size: 12, design: .monospaced)).foregroundStyle(Theme.muted)
                        .textSelection(.enabled)
                    if model.bundledRuntime && !model.trustBundledTools {
                        Text("On the first PSI run, macOS may ask you to approve individual StaMPS tools. Check their names and paths under the PHASE installation before choosing Open Anyway.")
                            .font(.system(size: 11)).foregroundStyle(Theme.muted).padding(.top, 6)
                    }
                }
            }
        }
    }

    private var footer: some View {
        HStack(spacing: 8) {
            Button("Back") { model.page -= 1 }
                .buttonStyle(PhaseButtonStyle())
                .disabled(model.page == 0 || model.page >= 5)
            Spacer()
            if model.page == 6 {
                Button("Close") { NSApplication.shared.terminate(nil) }
                    .buttonStyle(PhaseButtonStyle())
                Button("Open PHASE") { model.launch() }
                    .buttonStyle(PhaseButtonStyle(primary: true))
                    .keyboardShortcut(.defaultAction)
            } else if model.page < 5 {
                Button(model.page == 4 ? "Install" : "Continue") { model.next() }
                    .buttonStyle(PhaseButtonStyle(primary: true))
                    .keyboardShortcut(.defaultAction)
            }
        }
        .padding(.horizontal, 36).frame(height: 60)
        .background(.white.opacity(0.86))
        .overlay(alignment: .top) { Theme.separator.frame(height: 1) }
    }
}

@main
struct PHASEInstallerApp: App {
    var body: some Scene {
        WindowGroup {
            InstallerView()
        }
        .windowStyle(.titleBar)
        .windowResizability(.contentSize)
    }
}
