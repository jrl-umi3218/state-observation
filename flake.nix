{
  description = "Describes interfaces for state observers, and implements some observers (including linear and extended Kalman filters)";

  inputs.mc-rtc-nix.url = "github:mc-rtc/nixpkgs";

  outputs =
    inputs:
    inputs.mc-rtc-nix.lib.mkFlakoboros inputs (
      { lib, ... }:
      let
        cppStandards = [
          "17"
          "20"
        ];
        mkCppOverlay = std: _final: prev: {
          state-observation = prev.state-observation.overrideAttrs {
            cmakeFlags = prev.state-observation.cmakeFlags ++ [ "-DCMAKE_CXX_STANDARD=${std}" ];
          };
        };
      in
      {
        overrideAttrs.state-observation =
          { drv-prev, pkgs-final, ... }:
          {
            outputs = [
              "out"
              "doc"
            ];
            src = lib.cleanSource ./.;
            dontWrapQtApps = true; # FIXME: should not have been needed
            nativeBuildInputs = [
              pkgs-final.doxygen
              pkgs-final.graphviz
              pkgs-final.gbenchmark
              pkgs-final.jrl-cmakemodulesv2
            ]
            ++ drv-prev.nativeBuildInputs;
            cmakeFlags = drv-prev.cmakeFlags ++ [
              (lib.cmakeBool "INSTALL_DOCUMENTATION" true)
              (lib.cmakeBool "BUILD_TESTING" true)
            ];
            # Fontconfig error: Cannot load default config file: No such file: (null)
            env.FONTCONFIG_FILE = "${pkgs-final.fontconfig.out}/etc/fonts/fonts.conf";
            doCheck = true;
          };
        extends = lib.foldl' (acc: std: acc // { "cpp${std}" = mkCppOverlay std; }) { } cppStandards;
      }
    );
}
