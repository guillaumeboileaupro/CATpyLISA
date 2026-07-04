from catpylisa.config import load_config


def print_config() -> None:
    config = load_config()
    for key, value in config.as_dict().items():
        print(f"{key}: {value}")


if __name__ == "__main__":
    print_config()
