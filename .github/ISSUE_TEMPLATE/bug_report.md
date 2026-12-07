name: Bug report
description: Report a bug or security issue in nco
labels: ["bug", "triage"]
body:
  - type: markdown
    attributes:
      value: |
        Thank you for helping improve `nco`! Please fill in as much detail as possible.

  - type: textarea
    attributes:
      label: Description
      description: Describe the bug clearly and concisely.
      placeholder: What went wrong?
    validations:
      required: true

  - type: textarea
    attributes:
      label: Steps to Reproduce
      description: Minimal commands or configuration that trigger the bug.
      placeholder: |
        1. Build with: cmake -B build ...
        2. Run: ./build/nco -M kuramoto ... -p /tmp/out/
        3. Observe: ...
    validations:
      required: true

  - type: textarea
    attributes:
      label: Expected Behavior
      description: What should happen instead?
    validations:
      required: true

  - type: input
    attributes:
      label: Version
      description: Commit hash or output of `./build/nco -V`
    validations:
      required: true

  - type: input
    attributes:
      label: OS
      description: Operating system and distribution (e.g. Ubuntu 24.04, macOS 15)
    validations:
      required: true

  - type: input
    attributes:
      label: Compiler
      description: Compiler name and version (e.g. g++ 13.3.0)
    validations:
      required: true
