#from __future__ import division, print_function
#from __future__ import absolute_import
#from __future__ import unicode_literals

from configparser import ConfigParser
from sys import platform, stdout
from os import path
# from pkg_resources import resource_stream, resource_filename
from pysces import output_dir
from warnings import warn

_DEFAULT_CONFIG = {'Settings': {}}

# Settings of former versions that are no longer used; they are dropped silently when an
# old configuration file is read.
_OBSOLETE_SETTINGS = ('maxima_path',)

_DEFAULT_CONF_NAME = 'default_config.ini'
_USER_CONF_PATH = path.join(output_dir, 'psctb_config.ini')


class ConfigReader:
    _config = None

    @classmethod
    def reload_config(cls):
        cls._config = None

    @classmethod
    def get_config(cls):
        if not cls._config:
            cls._setup_config()
        return cls._config

    @classmethod
    def _setup_config(cls):
        default_conf = ConfigParser()
        default_conf._sections = _DEFAULT_CONFIG
        try:
            if not path.exists(_USER_CONF_PATH):
                ConfigWriter.write_config(_DEFAULT_CONFIG, _USER_CONF_PATH)
                user_conf = ConfigParser()
                user_conf._sections = _DEFAULT_CONFIG
            else:
                user_conf = cls._read_config(_USER_CONF_PATH)
                ConfigChecker.check_config('user configuration',
                                           _USER_CONF_PATH,
                                           user_conf._sections)
        except MissingSection as e:
            solution = ('falling back to default configuration.'
                        '\nDelete configuration file to restore defaults')
            ConfigChecker.warn_user(e, solution)
            user_conf = ConfigParser()
            user_conf.add_section('Settings')
        except MissingSetting as e:
            solution = ('falling back to default configuration.'
                        '\nSpecify setting to avoid using defaults')
            ConfigChecker.warn_user(e, solution)

        cls._config = cls._compose_config(default_conf, user_conf)
        for setting in _OBSOLETE_SETTINGS:
            cls._config.pop(setting, None)

        cls._config['platform'] = platform
        cls._config['stdout'] = stdout

    @staticmethod
    def _read_config(file_or_path):
        conf = ConfigParser()
        if type(file_or_path) is str:
            conf.read(file_or_path)
        else:
            conf.read_file(file_or_path)
        return conf

    @staticmethod
    def _compose_config(default_conf, user_conf):
        conf_dict = {}
        conf_dict.update(default_conf._sections['Settings'])
        conf_dict.update(user_conf._sections['Settings'])
        if '__name__' in conf_dict:
            conf_dict.pop('__name__')
        return conf_dict


class ConfigChecker:
    @staticmethod
    def _has_all_sections(config_name, config_path, config_dict):
        error_string = ('The {config_name} located at\n{config_path}\n'
                        'does not contain the required section\n'
                        '"{section}".')
        for section in list(_DEFAULT_CONFIG.keys()):
            if section not in config_dict:
                raise MissingSection(
                    error_string.format(**locals()))

    @staticmethod
    def _has_all_settings(config_name, config_path, config_dict):
        error_string = ('The {config_name} located at\n{config_path}\n'
                        'does not contain the required setting\n'
                        '"{setting}"\nunder the section\n"{section}".')
        for section in list(_DEFAULT_CONFIG.keys()):
            for setting in list(_DEFAULT_CONFIG[section].keys()):
                if setting not in config_dict[section]:
                    raise MissingSetting(
                        error_string.format(**locals()))

    @staticmethod
    def check_config(config_name, config_path, config_dict):
        ConfigChecker._has_all_sections(config_name, config_path, config_dict)
        ConfigChecker._has_all_settings(config_name, config_path, config_dict)

    @staticmethod
    def _get_exception_name(exception):
        return type(exception).__name__

    @staticmethod
    def warn_user(exception, solution):
        warning_string = ('\n\n'
                          'The following error was encountered:\n"{message}"'
                          '\n\n{solution}')
        if isinstance(exception, OSError) and exception.strerror:
            details = f'{exception.strerror}:\n{exception.filename}'
        else:
            details = str(exception)
        message = ConfigChecker._get_exception_name(exception) + ' - ' + details
        warn(warning_string.format(**locals()))


class ConfigWriter:
    @staticmethod
    def write_config(config_dict, config_path):
        conf = ConfigParser()
        for section, settings in config_dict.items():
            conf.add_section(section)
            for setting, value in settings.items():
                conf.set(section, setting, value)
        with open(config_path, 'w') as f:
            conf.write(f)


class MissingSetting(Exception):
    pass


class MissingSection(Exception):
    pass
